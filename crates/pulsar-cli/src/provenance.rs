//! Per-run provenance sidecar (`<out>.prov.json`), resolved config writer (`<out>.config.toml`),
//! `@PG` header formatter, and dirty-tree benchmark guard (`#17`, `#19`).

use pulsar_core::config::{PulsarConfig, sha256_hex};
use pulsar_core::index::rayon::prelude::*;
use pulsar_io::partial_file::{is_device_path, write_output};
use pulsar_io::retry_io::RetryIo;
use pulsar_io::sha_writer::{PreDigestGuard, sha256_reader};
use serde_json::{Value, json};
use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

/// `(git_sha, git_dirty)` of the repository in the current directory, else of this build: for the
/// guard on committed benchmark results only. A sidecar reports the build ([`collect_pulsar_meta`]).
#[must_use]
pub(crate) fn detect_git_state() -> (String, bool) {
    let runtime_sha = Command::new("git")
        .args(["rev-parse", "--short=12", "HEAD"])
        .output()
        .ok()
        .filter(|o| o.status.success())
        .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_owned())
        .filter(|s| !s.is_empty());
    let sha = runtime_sha.unwrap_or_else(|| env!("PULSAR_GIT_SHA").to_owned());

    let runtime_dirty = Command::new("git")
        .args([
            "status",
            "--porcelain",
            "--untracked-files=no",
            "--",
            ":(exclude)results/",
        ])
        .output()
        .ok()
        .filter(|o| o.status.success())
        .map(|o| !String::from_utf8_lossy(&o.stdout).trim().is_empty());
    let dirty = runtime_dirty.unwrap_or_else(|| env!("PULSAR_GIT_DIRTY") == "true");
    (sha, dirty)
}

/// Refuse to write benchmark results on a dirty working tree or unknown git SHA unless `allow_dirty` (`#19`).
pub(crate) fn enforce_clean_benchmark_tree(allow_dirty: bool) -> Result<(String, bool), io::Error> {
    let (sha, dirty) = detect_git_state();
    if !allow_dirty && (sha == "unknown" || dirty) {
        return Err(io::Error::other(format!(
            "Refusing to write benchmark results on dirty/untracked git state (git_sha={sha}, git_dirty={dirty}). \
             Commit all changes first or pass --allow-dirty for development runs."
        )));
    }
    Ok((sha, dirty))
}

/// Format a SAM `@PG` header line containing version, config SHA-256, and full command line (`#17`).
#[must_use]
pub(crate) fn format_sam_pg_line(cfg: &PulsarConfig, args: &[String]) -> String {
    let cl = args.join(" ").replace(['\r', '\n', '\t'], " ");
    let cfg_sha = cfg.sha256_hex();
    let ver = env!("CARGO_PKG_VERSION");
    format!("@PG\tID:pulsar\tPN:pulsar\tVN:{ver}\tDS:config_sha256={cfg_sha}\tCL:{cl}")
}

/// `(canonical path, bytes, sha256, mtime)`: valid only while the file has exactly that size and
/// mtime; keyed by canonical path, so a sidecar's relative paths never match files in another cwd
/// (#350).
pub(crate) type DigestEntry = (PathBuf, u64, String, SystemTime);
pub(crate) type ProvDigestCache = Vec<DigestEntry>;

fn is_cached(e: &DigestEntry, canon: &Path, bytes: u64, mtime: SystemTime) -> bool {
    e.0 == canon && (e.1, e.3) == (bytes, mtime)
}

/// Digests computed during the run: `(inputs, outputs)`.
pub(crate) type PreDigests<'a> = (&'a [DigestEntry], &'a [DigestEntry]);

/// Hash the regular-file `inputs` in the background on up to `workers` OS threads (not the Rayon
/// pool, which is aligning), so the end-of-run sidecar re-hashes only files that changed since;
/// this moves a multi-GB index / FASTQ digest off the critical path. Devices and streams are never read.
/// `None` if no thread could be started (everything is then hashed at the end, as before).
pub(crate) fn spawn_input_digests(
    inputs: &[&Path],
    workers: usize,
) -> Option<std::thread::JoinHandle<ProvDigestCache>> {
    let mut paths: Vec<PathBuf> = Vec::with_capacity(inputs.len());
    for p in inputs.iter().filter(|p| !is_device_path(p)) {
        if !paths.iter().any(|q| q == p) {
            paths.push(p.to_path_buf());
        }
    }
    let guard = PreDigestGuard::enter();
    let job = move || {
        let _guard = guard;
        let refs: Vec<&Path> = paths.iter().map(PathBuf::as_path).collect();
        let cache = load_prov_digest_cache(&refs);
        let mut todo: Vec<(&Path, u64)> = refs
            .into_iter()
            .filter_map(|p| {
                let m = fs::metadata(p).ok().filter(fs::Metadata::is_file)?;
                let (mtime, canon) = (m.modified().ok()?, fs::canonicalize(p).ok()?);
                let hit = cache.iter().any(|e| is_cached(e, &canon, m.len(), mtime));
                (!hit).then_some((p, m.len()))
            })
            .collect();
        if todo.is_empty() {
            return Vec::new();
        }
        // Largest files first so the outer thread hashes a big input instead of waiting idle.
        todo.sort_unstable_by_key(|a| std::cmp::Reverse(a.1));
        let next = AtomicUsize::new(0);
        let work = || -> ProvDigestCache {
            let mine = std::iter::from_fn(|| todo.get(next.fetch_add(1, Ordering::Relaxed)));
            mine.filter_map(|(p, _)| prehash_entry(p, &cache)).collect()
        };
        std::thread::scope(|s| {
            let n = workers.clamp(1, todo.len());
            let hs: Vec<_> = (1..n)
                .filter_map(|_| {
                    std::thread::Builder::new()
                        .name("pulsar-prov".to_owned())
                        .spawn_scoped(s, work)
                        .ok()
                })
                .collect();
            let mut out = work(); // this thread works too, so a failed spawn only slows hashing
            out.extend(hs.into_iter().filter_map(|h| h.join().ok()).flatten());
            out
        })
    };
    std::thread::Builder::new()
        .name("pulsar-prov".to_owned())
        .spawn(job)
        .ok()
}

/// Digest `(sha256, bytes)` of `path` computed while writing it, as a cache entry valid while the
/// file keeps that size and its current mtime.
pub(crate) fn written_digest_entry(
    path: &Path,
    (sha, bytes): (String, u64),
) -> Option<DigestEntry> {
    let meta = fs::metadata(path)
        .ok()
        .filter(|m| m.is_file() && m.len() == bytes)?;
    Some((
        fs::canonicalize(path).ok()?,
        bytes,
        sha,
        meta.modified().ok()?,
    ))
}

/// Digest of `path` valid while it keeps its size and pre-hash mtime; `None` when the sidecar
/// cache already has it, or it is not a regular file (the end-of-run digest then reports it).
fn prehash_entry(path: &Path, cache: &[DigestEntry]) -> Option<DigestEntry> {
    let meta = fs::metadata(path).ok().filter(fs::Metadata::is_file)?;
    let (mtime, canon) = (meta.modified().ok()?, fs::canonicalize(path).ok()?);
    if (cache.iter()).any(|e| is_cached(e, &canon, meta.len(), mtime)) {
        return None;
    }
    let (sha, bytes) = fs::File::open(path)
        .map(RetryIo::new)
        .and_then(sha256_reader)
        .ok()?;
    (bytes == meta.len()).then_some((canon, bytes, sha, mtime))
}

fn load_prov_digest_cache(in_paths: &[&Path]) -> ProvDigestCache {
    let mut cache = Vec::new();
    for p in in_paths {
        let prov_p = Path::new(&format!("{}.prov.json", p.display())).to_path_buf();
        let Some(val) = fs::read_to_string(&prov_p)
            .ok()
            .and_then(|s| serde_json::from_str::<Value>(&s).ok())
        else {
            continue;
        };
        // Relative entries resolve only against the writer's recorded `cwd`; older sidecars
        // lack it, so their relative entries are skipped (re-hashed) rather than guessed.
        let cwd = Path::new(val["cwd"].as_str().unwrap_or_default());
        for key in ["inputs", "outputs"] {
            for (path, bytes, sha, mtime) in val[key]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(prov_item)
            {
                let abs = cwd.join(path);
                if abs.is_absolute()
                    && let Ok(canon) = fs::canonicalize(&abs)
                {
                    cache.push((canon, bytes, sha.to_owned(), mtime));
                }
            }
        }
        // `<p>.prov.json` lists `p` as its first output, but under the path its own run used
        // (e.g. relative `-o x.pidx`); without this, every align re-hashes the 10 GB index.
        if let Some((path, bytes, sha, mtime)) = val["outputs"].get(0).and_then(prov_item)
            && Path::new(path).file_name() == p.file_name()
            && let Ok(canon) = fs::canonicalize(p)
        {
            cache.push((canon, bytes, sha.to_owned(), mtime));
        }
    }
    cache
}

/// `(path, bytes, sha256, mtime)`; `None` for an entry of an older sidecar without `mtime_ns`,
/// whose file may have been replaced since (it is hashed again).
fn prov_item(item: &Value) -> Option<(&str, u64, &str, SystemTime)> {
    Some((
        item["path"].as_str()?,
        item["bytes"].as_u64()?,
        item["sha256"].as_str()?,
        UNIX_EPOCH.checked_add(Duration::from_nanos(item["mtime_ns"].as_u64()?))?,
    ))
}

fn digest_json(path: &Path, sha: &str, bytes: u64, mtime: Option<SystemTime>) -> Value {
    let since = mtime.and_then(|t| t.duration_since(UNIX_EPOCH).ok());
    let ns = since.and_then(|d| u64::try_from(d.as_nanos()).ok());
    json!({ "path": path.display().to_string(), "sha256": sha, "bytes": bytes, "mtime_ns": ns })
}

#[expect(clippy::print_stderr, reason = "provenance digest I/O warning")]
fn digest_file(path: &Path, cache: &[DigestEntry]) -> Option<Value> {
    let meta = match fs::metadata(path) {
        Ok(m) => m,
        Err(e) => {
            eprintln!(
                "warning: failed to digest provenance input {}: {e}",
                path.display()
            );
            return None;
        }
    };
    if !meta.file_type().is_file() {
        return None;
    }
    let mtime = meta.modified().ok(); // before hashing, so a later change is noticed
    if let Some(mtime) = mtime
        && let Ok(canon) = fs::canonicalize(path)
        && let Some(e) = (cache.iter()).find(|e| is_cached(e, &canon, meta.len(), mtime))
    {
        return Some(digest_json(path, &e.2, e.1, Some(mtime)));
    }
    let (sha256, bytes) = match fs::File::open(path)
        .map(RetryIo::new)
        .and_then(sha256_reader)
    {
        Ok(v) => v,
        Err(e) => {
            eprintln!(
                "warning: failed to digest provenance input {}: {e}",
                path.display()
            );
            return None;
        }
    };
    Some(digest_json(path, &sha256, bytes, mtime))
}

fn read_trimmed_or_unknown(path: &str) -> String {
    fs::read_to_string(path).map_or_else(|_| "unknown".to_owned(), |s| s.trim().to_owned())
}

fn collect_host_meta(threads_used: usize) -> Value {
    let hostname = read_trimmed_or_unknown("/etc/hostname");
    let cpu_model = fs::read_to_string("/proc/cpuinfo")
        .ok()
        .and_then(|s| {
            s.lines()
                .find(|l| l.starts_with("model name"))
                .and_then(|l| l.split_once(':'))
                .map(|(_, v)| v.trim().to_owned())
        })
        .unwrap_or_else(|| "unknown".to_owned());
    let mem_total_gb = fs::read_to_string("/proc/meminfo")
        .ok()
        .and_then(|s| {
            s.lines()
                .find(|l| l.starts_with("MemTotal:"))
                .and_then(|l| l.split_whitespace().nth(1))
                .and_then(|v| v.parse::<f64>().ok())
        })
        .map_or(0.0, |kb| kb / (1024.0 * 1024.0));
    let kernel = read_trimmed_or_unknown("/proc/sys/kernel/osrelease");
    let governor = read_trimmed_or_unknown("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor");
    let n_cpus = std::thread::available_parallelism().map_or(1, usize::from);
    json!({
        "hostname": hostname,
        "cpu_model": cpu_model,
        "n_cpus_allocated": n_cpus,
        "threads_used": threads_used,
        "mem_total_gb": mem_total_gb,
        "kernel": kernel,
        "os": std::env::consts::OS,
        "governor": governor
    })
}

fn collect_scheduler_meta() -> Value {
    let job_id = std::env::var("SLURM_JOB_ID").unwrap_or_default();
    let scheduler_type = if job_id.is_empty() { "local" } else { "slurm" };
    json!({
        "scheduler_type": scheduler_type,
        "job_id": job_id,
        "partition": std::env::var("SLURM_JOB_PARTITION").unwrap_or_default(),
        "node_list": std::env::var("SLURM_JOB_NODELIST").unwrap_or_default()
    })
}

fn collect_pulsar_meta() -> Value {
    let binary_sha256 = std::env::current_exe()
        .ok()
        .and_then(|p| fs::File::open(p).ok())
        .and_then(|f| sha256_reader(f).ok())
        .map_or_else(|| "unknown".to_owned(), |(sha, _)| sha);
    let cargo_lock_sha256 = sha256_hex(include_bytes!("../../../Cargo.lock"));
    json!({
        "version": env!("CARGO_PKG_VERSION"),
        "git_sha": env!("PULSAR_GIT_SHA"), // of the build, not of the user's current directory
        "git_dirty": env!("PULSAR_GIT_DIRTY") == "true",
        "cargo_lock_sha256": cargo_lock_sha256,
        "rustc_version": env!("PULSAR_RUSTC_VERSION"),
        "rustflags": env!("PULSAR_RUSTFLAGS"),
        "target_cpu": env!("PULSAR_TARGET_CPU"),
        "binary_sha256": binary_sha256
    })
}

/// Current UNIX timestamp in seconds.
#[must_use]
pub(crate) fn current_unix_secs() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs())
}

/// True when `path` contains a `results` directory component.
#[must_use]
pub(crate) fn is_results_path(path: &Path) -> bool {
    path.components()
        .any(|c| c.as_os_str() == std::ffi::OsStr::new("results"))
}

/// Write `json_text` to `path` together with `.config.toml` and `.prov.json` sidecar files (`#271`).
pub(crate) fn write_json_with_sidecars<PI: AsRef<Path>, PO: AsRef<Path>>(
    path: &Path,
    subcommand: &str,
    config: &PulsarConfig,
    (run, json_text): ((u64, f64, i32), &str),
    io_paths: (&[PI], &[PO]),
) -> io::Result<()> {
    if let Some(parent) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        fs::create_dir_all(parent)?;
    }
    write_output(path, json_text)?;
    let mut resolved = config.clone();
    if resolved.threads == 0 {
        resolved.threads = pulsar_core::index::rayon::current_num_threads();
    }
    write_provenance_sidecars_with_io(
        path,
        (io_paths.0, io_paths.1, (&[], &[])),
        subcommand,
        &resolved,
        run,
    )
}

/// Write smoke-test `json_text` to `path` with `.config.toml` and `.prov.json` sidecars.
pub(crate) fn write_smoke_json_with_sidecars(
    path: &Path,
    subcommand: &str,
    config: &PulsarConfig,
    wall_s: f64,
    json_text: &str,
) -> io::Result<()> {
    write_json_with_sidecars::<&Path, &Path>(
        path,
        subcommand,
        config,
        ((current_unix_secs(), wall_s, 0), json_text),
        (&[], &[]),
    )
}

/// Validate that a `--rg` argument contains a non-empty `ID:` tag and no newline characters (`#271`).
pub(crate) fn validate_rg_line(rg: &str) -> Result<(), String> {
    if rg.contains(['\n', '\r']) || rg.contains("\\n") || rg.contains("\\r") {
        return Err("--rg must not contain newline or carriage-return characters".to_owned());
    }
    if pulsar_io::ga4gh::extract_rg_id(rg).is_none() {
        return Err(
            "--rg requires a non-empty ID:<id> tag (e.g. --rg '@RG\\tID:rg1\\tSM:s1')".to_owned(),
        );
    }
    Ok(())
}

/// SHA-256 `inputs` (reusing sidecar digests) and `outputs` concurrently; each file is one serial stream.
fn digest_inputs_and_outputs(
    in_paths: &[&Path],
    out_paths: &[&Path],
    (in_pre, out_pre): PreDigests<'_>,
) -> (Vec<Value>, Vec<Value>) {
    let mut cache = load_prov_digest_cache(in_paths);
    cache.extend_from_slice(in_pre);
    pulsar_core::index::rayon::join(
        || {
            in_paths
                .par_iter()
                .filter_map(|p| digest_file(p, &cache))
                .collect()
        },
        || {
            out_paths
                .par_iter()
                .filter_map(|p| digest_file(p, out_pre))
                .collect()
        },
    )
}

/// Write `<out>.config.toml` and `<out>.prov.json` sidecar files hashing both `inputs` and `outputs`
/// (`#271`); `pre` holds input and output digests already computed (see [`spawn_input_digests`]).
/// The last argument is the start time, the wall time and the exit code of the run.
pub(crate) fn write_provenance_sidecars_with_io<PI: AsRef<Path>, PO: AsRef<Path>>(
    out_path: &Path,
    (input_list, extra_outputs, pre): (&[PI], &[PO], PreDigests<'_>),
    hypothesis_id: &str,
    cfg: &PulsarConfig,
    (started_unix_s, wall_s, exit_code): (u64, f64, i32),
) -> io::Result<()> {
    if is_device_path(out_path) {
        return Ok(());
    }
    let cfg_toml = cfg.to_toml_string();
    let cfg_sha = sha256_hex(cfg_toml.as_bytes());
    let cfg_path = Path::new(&format!("{}.config.toml", out_path.display())).to_path_buf();
    write_output(&cfg_path, &cfg_toml)?;

    let mut in_paths: Vec<&Path> = Vec::with_capacity(input_list.len());
    for p in input_list {
        let p_ref = p.as_ref();
        if !is_device_path(p_ref) && !in_paths.contains(&p_ref) {
            in_paths.push(p_ref);
        }
    }
    let mut out_paths: Vec<&Path> = vec![out_path];
    for p in extra_outputs {
        let p_ref = p.as_ref();
        if !is_device_path(p_ref) && !out_paths.contains(&p_ref) {
            out_paths.push(p_ref);
        }
    }
    let t_dig = Instant::now();
    let (inputs, outputs) = digest_inputs_and_outputs(&in_paths, &out_paths, pre);
    let digest_s = t_dig.elapsed().as_secs_f64();
    let ended_unix_s = current_unix_secs().max(started_unix_s);
    let args: Vec<String> = std::env::args().collect();
    let cfg_val = serde_json::to_value(cfg).unwrap_or(Value::Null);
    let rec = json!({
        "schema_version": "1.0",
        "run_id": format!("{hypothesis_id}-{started_unix_s}"),
        "hypothesis_id": hypothesis_id,
        "started_at_unix_s": started_unix_s,
        "ended_at_unix_s": ended_unix_s,
        "wall_s": wall_s,
        "digest_s": digest_s,
        "max_rss_mb": pulsar_eval::h9_cohort::read_peak_rss_mib(),
        "exit_code": exit_code,
        "command_line": args,
        "cwd": std::env::current_dir().ok().and_then(|d| d.to_str().map(str::to_owned)),
        "config_resolved": cfg_val,
        "config_sha256": cfg_sha,
        "seed": cfg.seed,
        "pulsar": collect_pulsar_meta(),
        "inputs": inputs,
        "outputs": outputs,
        "host": collect_host_meta(cfg.threads),
        "scheduler": collect_scheduler_meta()
    });
    let prov_path = Path::new(&format!("{}.prov.json", out_path.display())).to_path_buf();
    let json_str = serde_json::to_string_pretty(&rec).map_err(io::Error::other)?;
    write_output(&prov_path, format!("{json_str}\n"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mtime_ns(p: &Path) -> io::Result<u64> {
        let since = fs::metadata(p)?.modified()?.duration_since(UNIX_EPOCH);
        let ns = since.map_err(io::Error::other)?.as_nanos();
        u64::try_from(ns).map_err(io::Error::other)
    }

    #[test]
    fn sha256_reader_matches_sha256_hex_across_chunk_boundaries() {
        for len in [0usize, 3, 55, 56, 64, 65, 65_536, 65_537] {
            let data: Vec<u8> = (0..len)
                .map(|i| u8::try_from(i % 251).unwrap_or(0))
                .collect();
            let (hex, n) = sha256_reader(io::Cursor::new(&data)).unwrap_or_default();
            assert_eq!(n, len as u64);
            assert_eq!(hex, sha256_hex(&data));
        }
    }

    #[test]
    fn provenance_sidecar_hashes_inputs_outputs_and_validates_rg() -> io::Result<()> {
        assert!(validate_rg_line("@RG\tID:rg1\nSM:s1").is_err());
        assert!(validate_rg_line("@RG\tID:rg1\rSM:s1").is_err());
        assert!(validate_rg_line("@RG\tID:rg1\tSM:s1").is_ok());
        let dir = std::env::temp_dir().join(format!("pulsar_prov_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let inp1 = dir.join("in1.fa");
        let out1 = dir.join("out1.sam");
        let out2 = dir.join("out2.tsv");
        fs::write(&inp1, b">chr1\nACGT\n")?;
        fs::write(&out1, b"sam_payload")?;
        fs::write(&out2, b"tsv_payload")?;
        let cfg = PulsarConfig::default();
        let io = (&[&inp1][..], &[&out2][..], (&[][..], &[][..]));
        write_provenance_sidecars_with_io(&out1, io, "align", &cfg, (100, 0.25, 0))?;
        let prov: Value =
            serde_json::from_str(&fs::read_to_string(dir.join("out1.sam.prov.json"))?)
                .map_err(io::Error::other)?;
        let _ = fs::remove_dir_all(&dir);
        assert!(prov["digest_s"].as_f64().is_some_and(|d| d >= 0.0));
        assert!(prov["ended_at_unix_s"].as_u64().unwrap_or(0) >= 100);
        assert_eq!(prov["inputs"].as_array().map_or(0, Vec::len), 1);
        assert_eq!(prov["outputs"].as_array().map_or(0, Vec::len), 2);
        assert_ne!(
            prov["pulsar"]["cargo_lock_sha256"].as_str(),
            Some("unknown")
        );
        Ok(())
    }

    #[test]
    fn background_input_digests_are_reused_until_the_file_changes() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_prov_pre_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let (fa, fifo_like) = (dir.join("ref.fa"), Path::new("/dev/null"));
        fs::write(&fa, b">c\nacgt\n")?;
        let pre = spawn_input_digests(&[&fa, &fa, fifo_like], 2)
            .and_then(|h| h.join().ok())
            .unwrap_or_default();
        let sha = |v: Option<Value>| v.map(|v| v["sha256"].clone());
        let want = json!(sha256_hex(b">c\nacgt\n"));
        assert_eq!(pre.len(), 1, "deduplicated, /dev skipped");
        assert_eq!(sha(digest_file(&fa, &pre)), Some(want));
        fs::write(&fa, b">c\nacgtacgt\n")?; // changed after the prehash: digested afresh
        let got = sha(digest_file(&fa, &pre));
        let _ = fs::remove_dir_all(&dir);
        assert_eq!(got, Some(json!(sha256_hex(b">c\nacgtacgt\n"))));
        Ok(())
    }

    #[test]
    fn written_digest_is_trusted_only_for_the_size_it_was_hashed_at() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_prov_out_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let bam = dir.join("x.bam");
        fs::write(&bam, b"bgzf")?;
        assert!(
            written_digest_entry(&bam, ("w".to_owned(), 5)).is_none(),
            "size mismatch"
        );
        let entry = written_digest_entry(&bam, ("w".to_owned(), 4))
            .into_iter()
            .collect::<Vec<_>>();
        let sha = |c: &[DigestEntry]| digest_file(&bam, c).map(|v| v["sha256"].clone());
        assert_eq!(
            sha(&entry),
            Some(json!("w")),
            "no second pass over the output"
        );
        fs::write(&bam, b"bgzf+")?;
        let got = sha(&entry);
        let _ = fs::remove_dir_all(&dir);
        assert_eq!(got, Some(json!(sha256_hex(b"bgzf+"))));
        Ok(())
    }

    #[test]
    fn digest_cache_reuses_own_sidecar_recorded_under_a_relative_path() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_prov_rel_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let idx = dir.join("x.pidx");
        fs::write(&idx, b"index")?;
        let sha = |mtime_ns: Value| -> io::Result<Option<Value>> {
            let out =
                json!({ "path": "x.pidx", "bytes": 5, "sha256": "cached", "mtime_ns": mtime_ns });
            let side = json!({ "outputs": [out] });
            fs::write(dir.join("x.pidx.prov.json"), side.to_string())?;
            let got = digest_file(&idx, &load_prov_digest_cache(&[idx.as_path()]));
            Ok(got.map(|v| v["sha256"].clone()))
        };
        let (now, real) = (mtime_ns(&idx)?, Some(json!(sha256_hex(b"index"))));
        assert_eq!(sha(json!(now))?, Some(json!("cached")));
        // IO-7: a same-size file with an older mtime (`mv`, `cp -p`) is not the one hashed then;
        // an older sidecar does not say which one it hashed.
        assert_eq!(sha(json!(now + 1))?, real);
        assert_eq!(sha(Value::Null)?, real);
        fs::remove_dir_all(&dir)
    }

    /// #350: a foreign sidecar's relative `ref.fa` (written from dir A) must not supply the
    /// digest of a different same-size `ref.fa` in the current dir B.
    #[test]
    fn digest_cache_ignores_relative_paths_from_another_cwd() -> io::Result<()> {
        let root = std::env::temp_dir().join(format!("pulsar_prov_cwd_{}", std::process::id()));
        let (a, b) = (root.join("A"), root.join("B"));
        fs::create_dir_all(&a)?;
        fs::create_dir_all(&b)?;
        fs::write(b.join("ref.fa"), b">c\nacgt\n")?;
        fs::write(a.join("ref.fa"), b">c\nACGT\n")?;
        fs::write(a.join("x.pidx"), b"index")?;
        let side = json!({
            "inputs": [{ "path": "ref.fa", "bytes": 8, "sha256": "a-cached", "mtime_ns": mtime_ns(&a.join("ref.fa"))? }],
            "outputs": [{ "path": "x.pidx", "bytes": 5, "sha256": "idx", "mtime_ns": mtime_ns(&a.join("x.pidx"))? }]
        });
        fs::write(a.join("x.pidx.prov.json"), side.to_string())?;
        // Process-wide cwd change: safe only under nextest (one process per test), not `cargo test` threads.
        std::env::set_current_dir(&b)?;
        let (idx, rel) = (a.join("x.pidx"), Path::new("ref.fa"));
        let got = digest_file(rel, &load_prov_digest_cache(&[rel, idx.as_path()]));
        let mut side = side;
        side["cwd"] = json!(a);
        fs::write(a.join("x.pidx.prov.json"), side.to_string())?;
        let a_ref = a.join("ref.fa");
        let hit = digest_file(&a_ref, &load_prov_digest_cache(&[a_ref.as_path(), &idx]));
        let _ = fs::remove_dir_all(&root);
        assert_eq!(
            hit.map(|v| v["sha256"].clone()),
            Some(json!("a-cached")),
            "a sidecar's recorded cwd resolves its relative entries"
        );
        assert_eq!(
            got.map(|v| v["sha256"].clone()),
            Some(json!(sha256_hex(b">c\nacgt\n"))),
            "B/ref.fa recorded with A/ref.fa's digest"
        );
        Ok(())
    }

    #[test]
    fn format_sam_pg_line_sanitizes_tabs_and_newlines() {
        let cfg = PulsarConfig::default();
        let args = vec![
            "pulsar".to_string(),
            "align".to_string(),
            "--comment\tfoo\nbar".to_string(),
        ];
        let line = format_sam_pg_line(&cfg, &args);
        assert!(!line.contains('\n'));
        assert!(!line.contains('\r'));
        // Only 5 tab-separated SAM fields in @PG header
        assert_eq!(line.matches('\t').count(), 5);
        assert!(line.contains("CL:pulsar align --comment foo bar"));
    }
}
