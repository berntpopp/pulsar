//! Build script capturing git SHA, dirty working-tree status, `rustc` version,
//! and target CPU flags for reproducible provenance records (`#19`).

use std::process::Command;

fn run_cmd(prog: &str, args: &[&str]) -> Option<String> {
    let out = Command::new(prog).args(args).output().ok()?;
    if !out.status.success() {
        return None;
    }
    Some(String::from_utf8_lossy(&out.stdout).trim().to_owned())
}

fn main() {
    println!("cargo:rerun-if-changed=../../.git/HEAD");
    println!("cargo:rerun-if-changed=../../.git/index");
    println!("cargo:rerun-if-changed=../../Cargo.lock");
    println!("cargo:rerun-if-changed=../../crates"); // an edited source makes the build dirty

    let git_sha = run_cmd("git", &["rev-parse", "--short=12", "HEAD"])
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "unknown".to_owned());
    let git_dirty = run_cmd(
        "git",
        &[
            "status",
            "--porcelain",
            "--untracked-files=no",
            "--",
            ":(exclude)results/",
        ],
    )
    .is_some_and(|s| !s.is_empty());
    let rustc_ver = std::env::var("RUSTC") // set by Cargo; `rustc` may not be on PATH
        .ok()
        .and_then(|rustc| run_cmd(&rustc, &["--version"]))
        .unwrap_or_else(|| "unknown".to_owned());
    let rustflags = std::env::var("CARGO_ENCODED_RUSTFLAGS")
        .or_else(|_| std::env::var("RUSTFLAGS"))
        .unwrap_or_default()
        .replace('\x1f', " ");
    let target_cpu = rustflags
        .split_whitespace()
        .find_map(|tok| tok.strip_prefix("target-cpu="))
        .unwrap_or("x86-64 (default)")
        .to_owned();

    println!("cargo:rustc-env=PULSAR_GIT_SHA={git_sha}");
    println!("cargo:rustc-env=PULSAR_GIT_DIRTY={git_dirty}");
    println!("cargo:rustc-env=PULSAR_RUSTC_VERSION={rustc_ver}");
    println!("cargo:rustc-env=PULSAR_RUSTFLAGS={rustflags}");
    println!("cargo:rustc-env=PULSAR_TARGET_CPU={target_cpu}");
}
