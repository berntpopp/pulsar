//! Async-signal-safe `SIGINT`/`SIGTERM` cleanup of live `<out>.partial` files.
#![allow(
    unsafe_code,
    reason = "POSIX sigaction/unlink/raise for SIGINT/SIGTERM .partial file cleanup"
)]

use std::os::unix::ffi::OsStrExt as _;
use std::path::Path;
use std::sync::Once;
use std::sync::atomic::{AtomicBool, AtomicU8, AtomicU64, Ordering, fence};

const MAX_SLOTS: usize = 32;
const MAX_PATH: usize = 4096;

/// Lock-free odd/even seqlock slot holding one live `.partial` path for async-signal-safe unlinking.
/// `state`: `0` = free, `1` = updating, `2` = live. Odd `seq` means `buf` is being written.
struct Slot {
    state: AtomicU8,
    seq: AtomicU64,
    buf: [AtomicU8; MAX_PATH],
}

impl Slot {
    const fn empty() -> Self {
        Self {
            state: AtomicU8::new(0),
            seq: AtomicU64::new(0),
            buf: [const { AtomicU8::new(0) }; MAX_PATH],
        }
    }
}

static SLOTS: [Slot; MAX_SLOTS] = [const { Slot::empty() }; MAX_SLOTS];
static INSTALL: Once = Once::new();
static CLEANING: AtomicBool = AtomicBool::new(false);

/// Register `path` to be unlinked on `SIGINT`/`SIGTERM`; returns its slot index if tracked.
pub(crate) fn register(path: &Path) -> Option<usize> {
    let bytes = path.as_os_str().as_bytes();
    if bytes.is_empty() || bytes.len() >= MAX_PATH || bytes.contains(&0) {
        return None;
    }
    INSTALL.call_once(install_handlers);
    for (idx, slot) in SLOTS.iter().enumerate() {
        if slot
            .state
            .compare_exchange(0, 1, Ordering::Acquire, Ordering::Relaxed)
            .is_ok()
        {
            slot.seq.fetch_add(1, Ordering::Release); // odd: write in progress
            for (dst, &b) in slot.buf.iter().zip(bytes) {
                dst.store(b, Ordering::Relaxed);
            }
            slot.buf[bytes.len()].store(0, Ordering::Relaxed);
            slot.seq.fetch_add(1, Ordering::Release); // even: publish complete path
            slot.state.store(2, Ordering::Release);
            return Some(idx);
        }
    }
    None
}

/// Remove a previously registered slot so a later signal will not unlink its path.
pub(crate) fn unregister(idx: usize) {
    if let Some(slot) = SLOTS.get(idx) {
        slot.state.store(1, Ordering::Release);
        slot.seq.fetch_add(2, Ordering::Release); // keep even while invalidating readers
        slot.state.store(0, Ordering::Release);
    }
}

fn install_handlers() {
    for sig in [libc::SIGINT, libc::SIGTERM] {
        install_one(sig);
    }
}

fn install_one(sig: libc::c_int) {
    // SAFETY: `libc::sigaction` is a plain C POD struct valid when all-zero initialized.
    let mut old: libc::sigaction = unsafe { core::mem::zeroed() };
    // SAFETY: Passing a null `act` pointer queries the current handler without modifying it.
    let rc = unsafe { libc::sigaction(sig, core::ptr::null(), &raw mut old) };
    if rc != 0 || old.sa_sigaction != libc::SIG_DFL {
        return;
    }
    // SAFETY: `libc::sigaction` is a plain C POD struct valid when all-zero initialized.
    let mut act: libc::sigaction = unsafe { core::mem::zeroed() };
    let handler: extern "C" fn(libc::c_int) = handle_signal;
    act.sa_sigaction = (handler as *const ()).addr();
    // Keep `sig` blocked while `unlink_all_live` finishes; `SA_RESETHAND` restores `SIG_DFL`.
    act.sa_flags = libc::SA_RESETHAND;
    // SAFETY: `act` holds an async-signal-safe `extern "C"` handler and valid POSIX flags.
    let _ = unsafe { libc::sigaction(sig, &raw const act, core::ptr::null_mut()) };
}

extern "C" fn handle_signal(sig: libc::c_int) {
    if !CLEANING.swap(true, Ordering::AcqRel) {
        unlink_all_live();
    }
    // SAFETY: `SA_RESETHAND` restored `SIG_DFL`; `raise` marks `sig` pending so the process
    // terminates with `sig` as soon as the kernel unblocks it on return from this handler.
    let _ = unsafe { libc::raise(sig) };
}

fn unlink_all_live() {
    let mut local = [0u8; MAX_PATH];
    for slot in &SLOTS {
        let seq = slot.seq.load(Ordering::Acquire);
        if (seq & 1) != 0 || slot.state.load(Ordering::Acquire) != 2 {
            continue;
        }
        for (dst, src) in local.iter_mut().zip(&slot.buf) {
            let b = src.load(Ordering::Relaxed);
            *dst = b;
            if b == 0 {
                break;
            }
        }
        local[MAX_PATH - 1] = 0;
        fence(Ordering::SeqCst);
        let still_live = slot.state.load(Ordering::Acquire) == 2
            && slot.seq.load(Ordering::Acquire) == seq
            && local[0] != 0;
        if still_live {
            // SAFETY: `local` is NUL-terminated and `libc::unlink` is POSIX async-signal-safe.
            let _ = unsafe { libc::unlink(local.as_ptr().cast::<libc::c_char>()) };
        }
    }
}
