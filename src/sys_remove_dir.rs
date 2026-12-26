#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `removeFileOrDir` at STAR/source/sysRemoveDir.cpp:7. Args: fpath: char, sb: struct stat, typeflag: int, ftwbuf: struct FTW"]
pub fn sysremovedir_l7_removefileordir(fpath: &std::path::Path, typeflag: i32) -> i32 {
    const FTW_F: i32 = 0;
    const FTW_DP: i32 = 5;
    if typeflag == FTW_F {
        let _ = std::fs::remove_file(fpath);
    } else if typeflag == FTW_DP {
        let _ = std::fs::remove_dir(fpath);
    } else {
        return -1;
    }
    0
}

#[doc = "Original `sysRemoveDir` at STAR/source/sysRemoveDir.cpp:25. Args: dirName: std::string"]
/// Recursively removes `dir_name` (symlinks are not followed, like nftw
/// FTW_PHYS). Callers must only pass directories that STAR owns: the
/// directories created by this run, or the STAR-reserved default names
/// `<prefix>_STARtmp/`, `<prefix>_STARpass1/`, `<prefix>_STARgenome/` that
/// upstream also clears at start-up. Never pass a user-supplied path.
pub fn sysremovedir_l25_sysremovedir(dir_name: &std::path::Path) -> std::io::Result<()> {
    std::fs::remove_dir_all(dir_name)
}

/// Remove the temporary directory at the end of a run, but only if this run
/// created it (upstream refuses an existing --outTmpDir, so this mirrors the
/// C++ behaviour without ever deleting a directory star-rs did not create).
pub fn sysremovedir_remove_created_tmp(p: &crate::parameters_chimeric::Parameters) -> bool {
    if !p.out_file_tmp_created || p.out_file_tmp.is_empty() {
        return false;
    }
    sysremovedir_l25_sysremovedir(std::path::Path::new(&p.out_file_tmp)).is_ok()
}

/// Prepare `p.out_file_tmp` like Parameters.cpp:483-497: the default
/// `<prefix>_STARtmp/` is cleared and re-created; a user --outTmpDir must not
/// exist (mkdir failure is fatal, exit code 102).
pub fn sysremovedir_prepare_tmp_dir(
    p: &mut crate::parameters_chimeric::Parameters,
    user_tmp_dir: bool,
) -> Result<(), String> {
    if p.run_restart_type == 1 {
        return Ok(());
    }
    if !user_tmp_dir {
        let _ = sysremovedir_l25_sysremovedir(std::path::Path::new(&p.out_file_tmp));
    }
    if create_dir_with_perm(&p.out_file_tmp, p.run_dir_perm).is_err() {
        return Err(crate::error_warning::fatal_error(
            crate::error_warning::EXIT_CODE_PARAMETER,
            format!(
                "EXITING because of fatal ERROR: could not make temporary directory: {}\nSOLUTION: (i) please check the path and writing permissions \n (ii) if you specified --outTmpDir, and this directory exists - please remove it before running STAR\n",
                p.out_file_tmp
            ),
        ));
    }
    p.out_file_tmp_created = true;
    Ok(())
}

/// Clear and re-create a STAR-reserved run directory (`_STARpass1/`,
/// `_STARgenome/`), like `sysRemoveDir(dir); mkdir(dir)` in Parameters.cpp.
pub fn sysremovedir_recreate_star_dir(
    dir: &str,
    run_dir_perm: u32,
    what: &str,
) -> Result<(), String> {
    let _ = sysremovedir_l25_sysremovedir(std::path::Path::new(dir));
    if create_dir_with_perm(dir, run_dir_perm).is_err() {
        return Err(crate::error_warning::fatal_error(
            crate::error_warning::EXIT_CODE_PARAMETER,
            format!(
                "EXITING because of fatal ERROR: could not make {}: {}\nSOLUTION: please check the path and writing permissions \n",
                what, dir
            ),
        ));
    }
    Ok(())
}

/// Non-recursive `mkdir(path, perm)`; fails if the directory exists.
pub fn create_dir_with_perm(path: &str, perm: u32) -> std::io::Result<()> {
    let mut builder = std::fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(if perm == 0 { 0o700 } else { perm });
    }
    #[cfg(not(unix))]
    let _ = perm;
    builder.create(path.trim_end_matches('/').to_string() + "/")
}
