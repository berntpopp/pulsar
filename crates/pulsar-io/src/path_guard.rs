//! Refuse a run whose outputs would replace one of its inputs or each other, before any file is
//! opened. Paths are compared after resolving symlinks and relative parts, and by inode (hard links).

use std::path::{Component, Path, PathBuf};

use crate::partial_file::is_device_path;

/// A command-line path and the flag that names it in messages.
pub type Named<'a> = (&'a str, &'a Path);

/// Most symlinks followed for one path (the kernel's own limit).
const MAX_LINKS: usize = 40;

/// Check every path in `outputs` (with the sidecars derived from it) against `inputs`, the other
/// outputs, and the `<output>.partial` files used while writing. Devices and FIFOs are never compared;
/// `/dev/stdin`, `/dev/stdout` and the like only as the regular file they are redirected to, and only
/// input against output (several outputs may share the standard output). An output named `-` or an existing directory is refused as well.
///
/// # Errors
/// A message that names both flags and the path.
pub fn check_paths(inputs: &[Named<'_>], outputs: &[Named<'_>]) -> Result<(), String> {
    let ins: Vec<Id<'_>> = inputs.iter().filter_map(Id::new).collect();
    let mut outs: Vec<Id<'_>> = Vec::with_capacity(outputs.len());
    for named in outputs {
        let (flag, path) = named;
        if path.as_os_str() == "-" {
            return Err(format!(
                "{flag} - is not supported; use {flag} /dev/stdout to write to standard output"
            ));
        }
        if path.is_dir() {
            return Err(format!("{flag} '{}' is a directory", path.display()));
        }
        let Some(out) = Id::new(named) else { continue };
        if let Some(input) = ins.iter().find(|i| out.replaces(i)) {
            return Err(format!(
                "{flag} '{}' would overwrite the input {} '{}'; choose another output path",
                path.display(),
                input.flag,
                input.path.display()
            ));
        }
        if is_device_path(path) {
            continue;
        }
        // Outputs are published by rename, so two hard links stay two files; only paths matter.
        if let Some(other) = outs
            .iter()
            .find(|o| o.resolved == out.resolved || out.is_partial_of(o) || o.is_partial_of(&out))
        {
            return Err(format!(
                "{} '{}' and {flag} '{}' would write the same file; choose different paths",
                other.flag,
                other.path.display(),
                path.display()
            ));
        }
        outs.push(out);
    }
    Ok(())
}

struct Id<'a> {
    flag: &'a str,
    path: &'a Path,
    resolved: PathBuf,
    inode: Option<(u64, u64)>,
}

impl<'a> Id<'a> {
    /// `None` for a path that is not a file: a device, a FIFO, a process substitution.
    fn new(&(flag, path): &Named<'a>) -> Option<Self> {
        let meta = std::fs::metadata(path).ok();
        let is_file = meta.as_ref().map(std::fs::Metadata::is_file);
        if !is_file.unwrap_or_else(|| !is_device_path(path)) {
            return None;
        }
        Some(Self {
            flag,
            path,
            resolved: resolve(path),
            inode: meta.as_ref().and_then(inode),
        })
    }

    /// Writing `self` destroys `input`: the same file, or `input` is the temporary `<self>.partial`.
    fn replaces(&self, input: &Self) -> bool {
        self.resolved == input.resolved
            || (self.inode.is_some() && self.inode == input.inode)
            || input.is_partial_of(self)
    }

    fn is_partial_of(&self, out: &Self) -> bool {
        let mut name = out.resolved.clone().into_os_string();
        name.push(".partial");
        self.resolved.as_os_str() == name
    }
}

#[cfg(unix)]
#[expect(clippy::unnecessary_wraps, reason = "no inode on other systems")]
fn inode(m: &std::fs::Metadata) -> Option<(u64, u64)> {
    use std::os::unix::fs::MetadataExt as _;
    Some((m.dev(), m.ino()))
}

#[cfg(not(unix))]
fn inode(_: &std::fs::Metadata) -> Option<(u64, u64)> {
    None
}

/// The absolute path without symlinks or `..`, also when the file or its directory does not exist yet.
pub(crate) fn resolve(path: &Path) -> PathBuf {
    resolve_links(path, MAX_LINKS)
}

fn resolve_links(path: &Path, links: usize) -> PathBuf {
    let path = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
    if let Ok(real) = path.canonicalize() {
        return real;
    }
    let Some(parent) = path.parent() else {
        return path;
    };
    if links > 0
        && let Ok(target) = std::fs::read_link(&path)
    {
        return resolve_links(&parent.join(target), links - 1);
    }
    let dir = resolve_links(parent, links);
    match path.components().next_back() {
        Some(Component::Normal(name)) => dir.join(name),
        Some(Component::ParentDir) => dir.parent().map_or_else(|| dir.clone(), Path::to_path_buf),
        _ => dir,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::io;

    fn clash(input: &Path, output: &Path) -> bool {
        check_paths(&[("--in", input)], &[("--out", output)]).is_err()
    }

    #[cfg(unix)]
    #[test]
    fn every_name_of_an_input_is_recognised() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_guard_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(dir.join("sub"))?;
        let input = dir.join("in.vcf");
        fs::write(&input, "x")?;
        fs::hard_link(&input, dir.join("hard"))?;
        std::os::unix::fs::symlink("in.vcf", dir.join("soft"))?;
        std::os::unix::fs::symlink(&dir, dir.join("sub/up"))?;
        for same in [
            "in.vcf",
            "./in.vcf",
            "sub/../in.vcf",
            "sub/up/in.vcf",
            "none/../in.vcf",
            "hard",
            "soft",
        ] {
            assert!(clash(&input, &dir.join(same)), "{same}");
            assert!(clash(&dir.join(same), &input) || same == "none/../in.vcf");
        }
        assert!(clash(&dir.join("o.sam.partial"), &dir.join("o.sam")));
        assert!(clash(&input, &dir.join("sub")), "a directory");
        assert!(!clash(&input, &dir.join("in.vcf.gz")));
        assert!(!clash(&input, &dir.join("sub/in.vcf")));
        fs::remove_dir_all(&dir)
    }

    #[cfg(unix)]
    #[test]
    fn outputs_that_do_not_exist_yet_are_compared_too() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_guard_out_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir)?;
        std::os::unix::fs::symlink("new.tsv", dir.join("dangling"))?;
        std::os::unix::fs::symlink("loop", dir.join("loop"))?;
        fs::write(dir.join("a"), "x")?;
        fs::hard_link(dir.join("a"), dir.join("b"))?;
        let two = |a: &str, b: &str| {
            let (a, b) = (dir.join(a), dir.join(b));
            check_paths(&[], &[("--a", a.as_path()), ("--b", b.as_path())])
        };
        for (a, b) in [
            ("new.tsv", "x/../new.tsv"),
            ("new.tsv", "dangling"),
            ("no/dir/f", "no/./dir/../dir/f"),
            ("o", "o.partial"),
            ("o.partial", "o"),
        ] {
            let e = two(a, b).err().unwrap_or_default();
            assert!(e.contains("--a") && e.contains("--b"), "{a} {b}: {e}");
        }
        // Hard-linked old results (a deduplicated directory) are replaced one by one.
        assert_eq!(two("a", "b"), Ok(()));
        assert_eq!(two("loop", "new.tsv"), Ok(()));
        let dev = Path::new("/dev/null");
        assert_eq!(
            check_paths(&[("i", dev)], &[("a", dev), ("b", dev)]),
            Ok(())
        );
        // Several outputs may share the standard output, wherever it goes.
        let stdout = Path::new("/dev/stdout");
        assert_eq!(check_paths(&[], &[("a", stdout), ("b", stdout)]), Ok(()));
        let e = check_paths(&[], &[("-o", Path::new("-"))]);
        assert!(e.is_err_and(|e| e.contains("/dev/stdout")));
        fs::remove_dir_all(&dir)
    }
}
