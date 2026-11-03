//! Per-run provenance sidecar (`<out>.prov.json`), resolved config writer (`<out>.config.toml`),
//! `@PG` header formatter, and dirty-tree benchmark guard (`#17`, `#19`).

use pulsar_core::config::{PulsarConfig, sha256_hex};
use serde_json::{Value, json};
use std::fs;
use std::io;
use std::path::Path;
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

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
        .args(["status", "--porcelain", "--untracked-files=no"])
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
    format!("@PG\tID:pulsar\tPN:pulsar\tVN:{ver}\tDS:config_sha256={cfg_sha}\tCL:{cl}")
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

fn digest_file(path: &Path) -> Option<Value> {
    let bytes = fs::read(path).ok()?;
    Some(json!({
        "path": path.display().to_string(),
        "sha256": sha256_hex(&bytes),
        "bytes": bytes.len()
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

/// Write `<out>.config.toml` and `<out>.prov.json` sidecar files for a completed run (`#17`, `#19`).
pub(crate) fn write_provenance_sidecars(
    out_path: &Path,
    hypothesis_id: &str,
    cfg: &PulsarConfig,
    started_unix_s: u64,
    wall_s: f64,
) -> io::Result<()> {
    let cfg_toml = cfg.to_toml_string();
    let cfg_sha = sha256_hex(cfg_toml.as_bytes());
    let cfg_path = Path::new(&format!("{}.config.toml", out_path.display())).to_path_buf();
    fs::write(&cfg_path, &cfg_toml)?;

    let ended_unix_s = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(started_unix_s, |d| d.as_secs());
    let (git_sha, git_dirty) = detect_git_state();
    let binary_sha256 = std::env::current_exe()
        .ok()
        .and_then(|p| fs::read(p).ok())
        .map_or_else(|| "unknown".to_owned(), |b| sha256_hex(&b));
    let cargo_lock_sha256 =
        fs::read("Cargo.lock").map_or_else(|_| "unknown".to_owned(), |b| sha256_hex(&b));

    let outputs: Vec<Value> = digest_file(out_path).into_iter().collect();
    let args: Vec<String> = std::env::args().collect();
    let cfg_val = serde_json::to_value(cfg).unwrap_or(Value::Null);
    let rec = json!({
        "schema_version": "1.0",
        "run_id": format!("{hypothesis_id}-{started_unix_s}"),
        "hypothesis_id": hypothesis_id,
        "started_at_unix_s": started_unix_s,
        "ended_at_unix_s": ended_unix_s,
        "wall_s": wall_s,
        "max_rss_mb": current_peak_rss_mb(),
        "exit_code": 0,
        "command_line": args,
        "config_resolved": cfg_val,
        "config_sha256": cfg_sha,
        "seed": cfg.seed,
        "pulsar": {
            "version": env!("CARGO_PKG_VERSION"),
            "git_sha": git_sha,
            "git_dirty": git_dirty,
            "cargo_lock_sha256": cargo_lock_sha256,
            "rustc_version": env!("PULSAR_RUSTC_VERSION"),
            "rustflags": env!("PULSAR_RUSTFLAGS"),
            "target_cpu": env!("PULSAR_TARGET_CPU"),
            "binary_sha256": binary_sha256
        },
        "inputs": [],
        "outputs": outputs,
        "host": collect_host_meta(cfg.threads),
        "scheduler": collect_scheduler_meta()
    });
    let prov_path = Path::new(&format!("{}.prov.json", out_path.display())).to_path_buf();
    let json_str = serde_json::to_string_pretty(&rec).map_err(io::Error::other)?;
    fs::write(prov_path, format!("{json_str}\n"))
}
