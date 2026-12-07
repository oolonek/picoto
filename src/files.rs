//! Digests, tab-separated tables and atomic publication shared by the bundle commands.

use anyhow::Result;
use sha2::{Digest, Sha256};
use std::{fs::File, io, path::Path};

/// Returns the lowercase hexadecimal SHA-256 digest of `bytes`.
pub(crate) fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

/// Returns the lowercase hexadecimal SHA-256 digest of the file at `path`.
pub(crate) fn file_digest(path: &Path) -> Result<String> {
    let mut hash = Sha256::new();
    io::copy(&mut File::open(path)?, &mut hash)?;
    Ok(format!("{:x}", hash.finalize()))
}

/// Creates a tab-separated table at `path` and writes its header row.
pub(crate) fn table(path: &Path, header: &[&str]) -> Result<csv::Writer<File>> {
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .terminator(csv::Terminator::Any(b'\n'))
        .from_path(path)?;
    writer.write_record(header)?;
    Ok(writer)
}

/// Publishes the finished `staging` directory as `destination`. On Linux, Android, Apple and Redox targets the rename is atomic and fails when the destination exists. On Windows it is a plain rename without that guarantee. Any other target is refused.
pub(crate) fn install(staging: &Path, destination: &Path) -> Result<()> {
    #[cfg(any(
        target_os = "linux",
        target_os = "android",
        target_vendor = "apple",
        target_os = "redox"
    ))]
    {
        use anyhow::Context as _;
        use rustix::fs::{CWD, RenameFlags, renameat_with};
        renameat_with(CWD, staging, CWD, destination, RenameFlags::NOREPLACE)
            .context("installing the result without replacing its destination")?;
        Ok(())
    }
    #[cfg(windows)]
    {
        use anyhow::Context as _;
        std::fs::rename(staging, destination).context("installing the result directory")
    }
    #[cfg(not(any(
        windows,
        target_os = "linux",
        target_os = "android",
        target_vendor = "apple",
        target_os = "redox"
    )))]
    {
        anyhow::bail!(
            "cannot install {} as {} because this platform has no atomic no-replace rename",
            staging.display(),
            destination.display()
        );
    }
}
