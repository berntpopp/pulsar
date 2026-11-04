//! Per-run provenance sidecar (`<out>.prov.json`), resolved config writer (`<out>.config.toml`),
//! `@PG` header formatter, and dirty-tree benchmark guard (`#17`, `#19`).

use pulsar_core::config::{PulsarConfig, sha256_compress, sha256_hex};
use pulsar_core::index::rayon::prelude::*;
use serde_json::{Value, json};
use std::fmt::Write as _;
use std::fs;
use std::io::{self, Read};
use std::path::Path;
use std::process::Command;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

/// Return `(git_sha, git_dirty)` from the live repository or compile-time fallback.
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
    let cl = args.join(" ");
    let cfg_sha = cfg.sha256_hex();
    let ver = env!("CARGO_PKG_VERSION");
    format!("@PG\tID:PULSAR\tPN:pulsar\tVN:{ver}\tDS:config_sha256={cfg_sha}\tCL:{cl}")
}

/// Read peak RSS in megabytes from `/proc/self/status` (`VmHWM`).
#[must_use]
pub(crate) fn current_peak_rss_mb() -> f64 {
    let Ok(status) = fs::read_to_string("/proc/self/status") else {
        return 0.0;
    };
    for line in status.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            let kb = rest
                .split_whitespace()
                .next()
                .and_then(|s| s.parse::<f64>().ok())
                .unwrap_or(0.0);
            return kb / 1024.0;
        }
    }
    0.0
}

fn sha256_reader(mut reader: impl Read) -> io::Result<(String, u64)> {
    let mut state: [u32; 8] = [
        0x6a09_e667,
        0xbb67_ae85,
        0x3c6e_f372,
        0xa54f_f53a,
        0x510e_527f,
        0x9b05_688c,
        0x1f83_d9ab,
        0x5be0_cd19,
    ];
    let mut buf = vec![0u8; 65_536];
    let mut tail = [0u8; 64];
    let (mut tail_len, mut total_bytes) = (0usize, 0u64);
    loop {
        let n = reader.read(&mut buf)?;
        if n == 0 {
            break;
        }
        total_bytes += n as u64;
        let mut slice = &buf[..n];
        if tail_len > 0 {
            let take = (64 - tail_len).min(slice.len());
            tail[tail_len..tail_len + take].copy_from_slice(&slice[..take]);
            tail_len += take;
            slice = &slice[take..];
            if tail_len < 64 {
                continue;
            }
            sha256_compress(&mut state, &tail);
        }
        let (chunks, rem) = slice.as_chunks::<64>();
        for blk in chunks {
            sha256_compress(&mut state, blk);
        }
        tail[..rem.len()].copy_from_slice(rem);
        tail_len = rem.len();
    }
    let mut pad = [0u8; 128];
    pad[..tail_len].copy_from_slice(&tail[..tail_len]);
    pad[tail_len] = 0x80;
    let pad_total = if tail_len < 56 { 64 } else { 128 };
    pad[pad_total - 8..pad_total].copy_from_slice(&(total_bytes * 8).to_be_bytes());
    for blk in pad[..pad_total].as_chunks::<64>().0 {
        sha256_compress(&mut state, blk);
    }
    let mut out = String::with_capacity(64);
    for w in state {
        let _ = write!(out, "{w:08x}");
    }
    Ok((out, total_bytes))
}

fn digest_file(path: &Path) -> Option<Value> {
    let meta = fs::metadata(path).ok()?;
    if !meta.file_type().is_file() {
        return None;
    }
    let file = fs::File::open(path).ok()?;
    let (sha256, bytes) = sha256_reader(file).ok()?;
    Some(json!({
        "path": path.display().to_string(),
        "sha256": sha256,
        "bytes": bytes
    }))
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
    let (git_sha, git_dirty) = detect_git_state();
    let binary_sha256 = std::env::current_exe()
        .ok()
        .and_then(|p| fs::File::open(p).ok())
        .and_then(|f| sha256_reader(f).ok())
        .map_or_else(|| "unknown".to_owned(), |(sha, _)| sha);
    let cargo_lock_sha256 = fs::read("Cargo.lock").map_or_else(
        |_| sha256_hex(include_bytes!("../../../Cargo.lock")),
        |b| sha256_hex(&b),
    );
    json!({
        "version": env!("CARGO_PKG_VERSION"),
        "git_sha": git_sha,
        "git_dirty": git_dirty,
        "cargo_lock_sha256": cargo_lock_sha256,
        "rustc_version": env!("PULSAR_RUSTC_VERSION"),
        "rustflags": env!("PULSAR_RUSTFLAGS"),
        "target_cpu": env!("PULSAR_TARGET_CPU"),
        "binary_sha256": binary_sha256
    })
}

/// Write `<out>.config.toml` and `<out>.prov.json` sidecar files for a completed run (`#17`, `#19`).
pub(crate) fn write_provenance_sidecars(
    out_path: &Path,
    hypothesis_id: &str,
    cfg: &PulsarConfig,
    started_unix_s: u64,
    wall_s: f64,
) -> io::Result<()> {
    write_provenance_sidecars_with_outputs::<&Path>(
        out_path,
        &[],
        hypothesis_id,
        cfg,
        (started_unix_s, wall_s),
    )
}

/// Write `<out>.config.toml` and `<out>.prov.json` sidecar files recording all generated `extra_outputs`.
pub(crate) fn write_provenance_sidecars_with_outputs<P: AsRef<Path>>(
    out_path: &Path,
    extra_outputs: &[P],
    hypothesis_id: &str,
    cfg: &PulsarConfig,
    timing: (u64, f64),
) -> io::Result<()> {
    if out_path.starts_with("/dev") {
        return Ok(());
    }
    let (started_unix_s, wall_s) = timing;
    let cfg_toml = cfg.to_toml_string();
    let cfg_sha = sha256_hex(cfg_toml.as_bytes());
    let cfg_path = Path::new(&format!("{}.config.toml", out_path.display())).to_path_buf();
    fs::write(&cfg_path, &cfg_toml)?;

    let mut out_paths: Vec<&Path> = vec![out_path];
    for p in extra_outputs {
        let p_ref = p.as_ref();
        if !p_ref.starts_with("/dev") && !out_paths.contains(&p_ref) {
            out_paths.push(p_ref);
        }
    }
    let t_dig = Instant::now();
    // shortcut: re-reads outputs in parallel; hash inline while writing only if parallel hashing is still too slow
    let outputs: Vec<Value> = out_paths
        .par_iter()
        .filter_map(|p| digest_file(p))
        .collect();
    let digest_s = t_dig.elapsed().as_secs_f64();
    let ended_unix_s = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(started_unix_s, |d| d.as_secs());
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
        "max_rss_mb": current_peak_rss_mb(),
        "exit_code": 0,
        "command_line": args,
        "config_resolved": cfg_val,
        "config_sha256": cfg_sha,
        "seed": cfg.seed,
        "pulsar": collect_pulsar_meta(),
        "inputs": [],
        "outputs": outputs,
        "host": collect_host_meta(cfg.threads),
        "scheduler": collect_scheduler_meta()
    });
    let prov_path = Path::new(&format!("{}.prov.json", out_path.display())).to_path_buf();
    let json_str = serde_json::to_string_pretty(&rec).map_err(io::Error::other)?;
    fs::write(prov_path, format!("{json_str}\n"))
}

#[cfg(test)]
mod tests {
    use super::*;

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
    fn provenance_sidecar_hashes_outputs_in_parallel_and_records_digest_s() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_prov_{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let out1 = dir.join("out1.sam");
        let out2 = dir.join("out2.tsv");
        fs::write(&out1, b"sam_payload")?;
        fs::write(&out2, b"tsv_payload")?;
        let cfg = PulsarConfig::default();
        write_provenance_sidecars_with_outputs(&out1, &[&out2], "align", &cfg, (100, 0.25))?;
        let prov: Value =
            serde_json::from_str(&fs::read_to_string(dir.join("out1.sam.prov.json"))?)
                .map_err(io::Error::other)?;
        let _ = fs::remove_dir_all(&dir);
        assert!(prov["digest_s"].as_f64().is_some_and(|d| d >= 0.0));
        assert!(prov["ended_at_unix_s"].as_u64().unwrap_or(0) >= 100);
        assert_eq!(prov["outputs"].as_array().map_or(0, Vec::len), 2);
        assert_ne!(
            prov["pulsar"]["cargo_lock_sha256"].as_str(),
            Some("unknown")
        );
        Ok(())
    }
}
