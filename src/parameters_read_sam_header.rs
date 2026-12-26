#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `Parameters::readSAMheader` at STAR/source/Parameters_readSAMheader.cpp:6. Args: readFilesCommandString: string, readFilesNames: vector<string>"]
pub fn parameters_readsamheader_l6_parameters_readsamheader(
    p: &mut crate::parameters_chimeric::Parameters,
    read_files_command_string: &str,
    read_files_names: &[String],
    command_outputs: &[String],
) -> Result<Vec<String>, String> {
    if read_files_command_string.is_empty() {
        while p.read_in_0.as_bytes().get(p.read_in_0_pos).copied() == Some(b'@') {
            let line_start = p.read_in_0_pos;
            let line_end = p.read_in_0[line_start..]
                .find('\n')
                .map(|offset| line_start + offset)
                .unwrap_or(p.read_in_0.len());
            let str1 = &p.read_in_0[line_start..line_end];
            p.read_in_0_pos = if line_end < p.read_in_0.len() {
                line_end + 1
            } else {
                line_end
            };
            if str1.get(1..3) != Some("HD") && str1.get(1..3) != Some("SQ") {
                p.sam_header_extra.push_str(str1);
                p.sam_header_extra.push('\n');
            }
        }
        return Ok(Vec::new());
    }

    let tmp_fifo = format!("{}tmp.fifo.header", p.out_file_tmp);
    let mut commands = Vec::new();
    for ii in 0..read_files_names.len() {
        let com1 = format!(
            "{}   {} > {}&",
            read_files_command_string, read_files_names[ii], tmp_fifo
        );
        commands.push(com1);

        let tmp_fifo_in = command_outputs.get(ii).map(|s| s.as_str()).unwrap_or("");
        let mut pos = 0usize;
        while tmp_fifo_in.as_bytes().get(pos).copied() == Some(b'@') {
            let line_start = pos;
            let line_end = tmp_fifo_in[line_start..]
                .find('\n')
                .map(|offset| line_start + offset)
                .unwrap_or(tmp_fifo_in.len());
            let str1 = &tmp_fifo_in[line_start..line_end];
            pos = if line_end < tmp_fifo_in.len() {
                line_end + 1
            } else {
                line_end
            };
            if str1.get(1..3) != Some("HD") && str1.get(1..3) != Some("SQ") && !p.two_pass_pass2 {
                p.sam_header_extra.push_str(str1);
                p.sam_header_extra.push('\n');
            }
        }
    }
    Ok(commands)
}

/// Header lines (except @HD/@SQ) of the input SAM read files, read like
/// `Parameters::readSAMheader` (Parameters_readSAMheader.cpp):
/// - no readFilesCommandString (one file per mate, no command): the leading
///   @-lines of the first file;
/// - several files without a command (C++ readFilesCommandString "cat   ") or a
///   --readFilesCommand: the leading @-lines of every file of mate 1. Only the
///   header is read: a command's output is streamed and the command is killed
///   once the first non-@ line is seen (C++ closes its FIFO).
pub fn parameters_read_input_sam_header(
    p: &crate::parameters_chimeric::Parameters,
) -> Result<String, String> {
    let mut extra = String::new();
    let Some(files) = p.read_files_names.first() else {
        return Ok(extra);
    };
    let builtin = p.read_files_command_string.is_empty()
        || p.read_files_command.first().map(String::as_str) == Some("-");
    let files_to_read = if p.read_files_command_string.is_empty() {
        &files[..files.len().min(1)]
    } else {
        &files[..]
    };
    for file_name in files_to_read {
        if builtin {
            let mut reader = crate::io_utils::open_bufread_auto_gzip(file_name).map_err(|_| {
                format!(
                    "EXITING because of fatal input ERROR: could not open readFilesIn={}\n",
                    file_name
                )
            })?;
            read_sam_header_lines(&mut reader, &mut extra)?;
        } else {
            let shell = if p.sys_shell.is_empty() || p.sys_shell == "-" {
                "/bin/sh"
            } else {
                p.sys_shell.as_str()
            };
            let command = format!("{}   \"{}\"", p.read_files_command_string, file_name);
            let mut child = std::process::Command::new(shell)
                .arg("-c")
                .arg(&command)
                .stdin(std::process::Stdio::null())
                .stdout(std::process::Stdio::piped())
                .stderr(std::process::Stdio::inherit())
                .spawn()
                .map_err(|e| {
                    format!(
                        "EXITING: because of fatal EXECUTION error: failed to execute readFilesCommand {}\n{}\n",
                        command, e
                    )
                })?;
            let stdout = child.stdout.take();
            let mut guard = KillOnDrop { child };
            if let Some(stdout) = stdout {
                let mut reader = std::io::BufReader::new(stdout);
                let read = read_sam_header_lines(&mut reader, &mut extra);
                drop(reader); // close the pipe before killing the command
                guard.finish();
                read?;
            }
        }
    }
    Ok(extra)
}

/// Kills and reaps the header-reading command (also on early return).
struct KillOnDrop {
    child: std::process::Child,
}

impl KillOnDrop {
    fn finish(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

impl Drop for KillOnDrop {
    fn drop(&mut self) {
        self.finish();
    }
}

fn read_sam_header_lines<R: std::io::BufRead + ?Sized>(
    reader: &mut R,
    extra: &mut String,
) -> Result<(), String> {
    let mut line = Vec::new();
    loop {
        let buf = reader.fill_buf().map_err(|e| e.to_string())?;
        if buf.first() != Some(&b'@') {
            return Ok(());
        }
        line.clear();
        reader.read_until(b'\n', &mut line).map_err(|e| e.to_string())?;
        if line.last() == Some(&b'\n') {
            line.pop();
        }
        if line.get(1..3) != Some(b"HD") && line.get(1..3) != Some(b"SQ") {
            extra.push_str(&String::from_utf8_lossy(&line));
            extra.push('\n');
        }
    }
}
