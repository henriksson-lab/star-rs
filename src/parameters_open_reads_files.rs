#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `Parameters::openReadsFiles` at STAR/source/Parameters_openReadsFiles.cpp:5. Args: "]
pub fn parameters_openreadsfiles_l5_parameters_openreadsfiles(
    p: &mut crate::parameters_chimeric::Parameters,
    existing_files: &std::collections::BTreeSet<String>,
) -> Result<crate::parameters_chimeric::OpenReadsFilesResult, String> {
    let mut result = crate::parameters_chimeric::OpenReadsFilesResult::default();

    if p.read_files_command_string.is_empty() {
        p.read_files_command_pid.resize(p.read_files_in.len(), 0);
        p.read_in_open.resize(p.read_files_in.len(), false);
        for ii in 0..p.read_files_in.len() {
            p.read_files_command_pid[ii] = 0;
            if p.read_in_open[ii] {
                p.read_in_open[ii] = false;
            }
            let rf_name = format!("{}{}", p.read_files_prefix_final, p.read_files_in[ii]);
            if !existing_files.contains(&rf_name) {
                return Err(format!(
                    "EXITING because of fatal input ERROR: could not open readFilesIn={}\n",
                    rf_name
                ));
            }
            p.read_in_open[ii] = true;
            result.opened_inputs.push(rf_name);
        }
    } else {
        p.read_files_in_tmp.clear();
        p.read_files_command_pid.resize(p.read_files_names.len(), 0);
        p.read_in_open.resize(p.read_files_names.len(), false);

        for imate in 0..p.read_files_names.len() {
            let fifo = format!("{}tmp.fifo.read{}", p.out_file_tmp, imate + 1);
            p.read_files_in_tmp.push(fifo.clone());
            result.read_files_in_tmp.push(fifo.clone());
            result
                .log_main
                .push_str(&format!("\n   Input read files for mate {} :\n", imate + 1));

            let command_file_name = format!("{}/readsCommand_read{}", p.out_file_tmp, imate + 1);
            result
                .reads_command_file_names
                .push(command_file_name.clone());
            let mut command_file = String::new();
            if p.sys_shell != "-" && !p.sys_shell.is_empty() {
                command_file.push_str(&format!("#!{}\n", p.sys_shell));
            }
            command_file.push_str(&format!("exec > \"{}\"\n", fifo));

            for ifile in 0..p.read_files_n as usize {
                let Some(file_name) = p.read_files_names.get(imate).and_then(|v| v.get(ifile))
                else {
                    return Err(format!(
                        "EXITING: because of fatal INPUT file error: could not open read file: \nSOLUTION: check that this file exists and has read permision.\n"
                    ));
                };

                if existing_files.contains(file_name) {
                    result
                        .log_main
                        .push_str(&format!("-rw-r--r-- 1 user group 0 {}\n", file_name));
                } else {
                    result
                        .log_main
                        .push_str(&format!(" Could not ls {}\n", file_name));
                    return Err(format!(
                        "EXITING: because of fatal INPUT file error: could not open read file: {}\nSOLUTION: check that this file exists and has read permision.\n",
                        file_name
                    ));
                }

                command_file.push_str(&format!("echo FILE {}\n", ifile));
                command_file.push_str(&format!(
                    "{}   \"{}\"\n",
                    p.read_files_command_string, file_name
                ));
            }

            result
                .log_main
                .push_str(&format!("\n   readsCommandsFile:\n{}\n", command_file));
            result.reads_command_file_contents.push(command_file);
            p.read_files_command_pid[imate] = (imate + 1) as i32;
            result.command_pids.push(p.read_files_command_pid[imate]);
            p.read_in_open[imate] = true;
            result.opened_inputs.push(fifo);
        }
    }

    p.read_files_index = 0;
    if p.read_files_type_n == 10 {
        let names = p.read_files_names.first().cloned().unwrap_or_default();
        let commands = parameters_readsamheader_l6_parameters_readsamheader(
            p,
            &p.read_files_command_string.clone(),
            &names,
            &[],
        )?;
        result.sam_header_commands = commands;
    }

    Ok(result)
}

/// Streaming reader over several read files of one mate: emits `FILE <i>\n`
/// before each file (like the `echo FILE i` lines of STAR's readsCommand
/// script) and the file contents, decompressing gzip files transparently.
/// Files are opened lazily, one at a time, so memory use is independent of
/// input size. With `command` (shell, --readFilesCommand) each file is read
/// through its own run of the command instead.
struct MultiFileRead {
    files: Vec<String>,
    command: Option<(String, String)>,
    next_file: usize,
    current: Option<crate::io_utils::ReadStream>,
    pending: Vec<u8>,
    pending_pos: usize,
    last_byte: u8,
}

impl MultiFileRead {
    fn new(files: Vec<String>, command: Option<(String, String)>) -> Self {
        Self {
            files,
            command,
            next_file: 0,
            current: None,
            pending: Vec::new(),
            pending_pos: 0,
            last_byte: b'\n',
        }
    }

    /// Open the next file (or start the command on it) and queue its marker.
    fn open_next_file(&mut self) -> std::io::Result<()> {
        let file_name = &self.files[self.next_file];
        let stream: crate::io_utils::ReadStream = match &self.command {
            Some((shell, command)) => {
                let mut child =
                    spawn_read_files_command(shell, command, file_name, std::process::Stdio::inherit())
                        .map_err(|e| {
                            std::io::Error::new(
                                e.kind(),
                                format!(
                                    "EXITING: because of fatal EXECUTION error: Failed vforking readFilesCommand\n{}: {}\n",
                                    e.raw_os_error().unwrap_or(0),
                                    e
                                ),
                            )
                        })?;
                let stdout = child.stdout.take();
                Box::new(std::io::BufReader::with_capacity(
                    1 << 16,
                    CommandRead { child, stdout },
                ))
            }
            None => crate::io_utils::open_bufread_auto_gzip(file_name)
                .map_err(|e| std::io::Error::new(e.kind(), read_file_openable_error(file_name)))?,
        };
        self.current = Some(stream);
        self.pending.clear();
        self.pending_pos = 0;
        self.pending
            .extend_from_slice(format!("FILE {}\n", self.next_file).as_bytes());
        self.last_byte = b'\n';
        self.next_file += 1;
        Ok(())
    }
}

impl std::io::Read for MultiFileRead {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        loop {
            if self.pending_pos < self.pending.len() {
                let n = (self.pending.len() - self.pending_pos).min(buf.len());
                buf[..n].copy_from_slice(&self.pending[self.pending_pos..self.pending_pos + n]);
                self.pending_pos += n;
                return Ok(n);
            }
            if let Some(current) = self.current.as_mut() {
                let n = current.read(buf)?;
                if n > 0 {
                    self.last_byte = buf[n - 1];
                    return Ok(n);
                }
                self.current = None;
                self.pending.clear();
                self.pending_pos = 0;
                if self.last_byte != b'\n' {
                    // keep the FILE marker on its own line
                    self.pending.push(b'\n');
                }
                continue;
            }
            if self.next_file >= self.files.len() {
                return Ok(0);
            }
            self.open_next_file()?;
        }
    }
}

/// The shell that runs `--readFilesCommand`.
pub(crate) fn read_files_command_shell(p: &crate::parameters_chimeric::Parameters) -> &str {
    if p.sys_shell.is_empty() || p.sys_shell == "-" {
        "/bin/sh"
    } else {
        p.sys_shell.as_str()
    }
}

/// Run `<command>   <file_name>` in `shell`, with stdout piped. The command is
/// shell code, as documented. The file name is an argument of the shell, so
/// that it reaches the command literally, whatever characters it contains.
pub(crate) fn spawn_read_files_command(
    shell: &str,
    command: &str,
    file_name: &str,
    stdin: std::process::Stdio,
) -> std::io::Result<std::process::Child> {
    std::process::Command::new(shell)
        .arg("-c")
        .arg(format!("{command}   \"$1\"\n"))
        .arg(shell) // $0
        .arg(file_name) // $1
        .stdin(stdin)
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::inherit())
        .spawn()
}

/// stdout of a `--readFilesCommand` child process. The exit status is not
/// checked (as in STAR); on drop the child is killed (STAR's closeReadsFiles
/// does the same) and reaped.
struct CommandRead {
    child: std::process::Child,
    stdout: Option<std::process::ChildStdout>,
}

impl std::io::Read for CommandRead {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        match self.stdout.as_mut() {
            Some(stdout) => stdout.read(buf),
            None => Ok(0),
        }
    }
}

impl Drop for CommandRead {
    fn drop(&mut self) {
        self.stdout = None;
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

fn read_file_openable_error(file_name: &str) -> String {
    format!(
        "EXITING: because of fatal INPUT file error: could not open read file: {}\nSOLUTION: check that this file exists and has read permision.\n",
        file_name
    )
}

/// Open the streaming read inputs, one per entry of `readFilesNames`
/// (STAR's `Parameters::openReadsFiles`). Nothing is buffered beyond a fixed
/// read buffer:
/// - no `--readFilesCommand` and one file per mate: the file is read directly
///   (gzip is detected by peeking the magic bytes; no seeking, so FIFOs,
///   process substitution and /dev/stdin work);
/// - several files per mate without a command: files are streamed one after
///   another with `FILE <i>` markers (gzip detected per file);
/// - `--readFilesCommand`: `<cmd> "file"` is run through `--sysShell` (default
///   /bin/sh), once per file, and its stdout is streamed with the same
///   markers. STAR runs one script for all files, with `echo FILE i` between
///   them; that script is still what Log.out shows. The command's exit status
///   is ignored, as in STAR.
///
/// Returns the streams and the Log.out text.
pub fn parameters_open_read_input_streams(
    p: &crate::parameters_chimeric::Parameters,
) -> Result<(Vec<crate::io_utils::ReadStream>, String), String> {
    let mut log_main = String::new();
    let mut streams: Vec<crate::io_utils::ReadStream> = Vec::new();
    let n_streams = if p.read_files_names.is_empty() {
        p.read_files_in.len()
    } else {
        p.read_files_names.len()
    };

    if p.read_files_command_string.is_empty() {
        for ii in 0..n_streams {
            let rf_name = p
                .read_files_names
                .get(ii)
                .and_then(|v| v.first())
                .cloned()
                .unwrap_or_else(|| {
                    format!(
                        "{}{}",
                        p.read_files_prefix_final,
                        p.read_files_in.get(ii).cloned().unwrap_or_default()
                    )
                });
            streams.push(
                crate::io_utils::open_bufread_auto_gzip(&rf_name).map_err(|_| {
                    format!(
                        "EXITING because of fatal input ERROR: could not open readFilesIn={}\n",
                        rf_name
                    )
                })?,
            );
        }
        return Ok((streams, log_main));
    }

    let builtin_cat = p.read_files_command.first().map(|s| s.as_str()) == Some("-");
    for imate in 0..n_streams {
        log_main.push_str(&format!("\n   Input read files for mate {} :\n", imate + 1));
        let files: Vec<String> = (0..p.read_files_n as usize)
            .map(|ifile| {
                p.read_files_names
                    .get(imate)
                    .and_then(|v| v.get(ifile))
                    .cloned()
                    .ok_or_else(|| read_file_openable_error(""))
            })
            .collect::<Result<_, _>>()?;
        let mut command_file = String::new();
        for (ifile, file_name) in files.iter().enumerate() {
            // STAR: try to open the files - throw an error if a file cannot be opened
            match std::fs::File::open(file_name) {
                Ok(_) => log_main.push_str(&format!("{}\n", file_name)),
                Err(_) => {
                    log_main.push_str(&format!("!!!!! WARNING:  Could not ls {}\n", file_name));
                    return Err(read_file_openable_error(file_name));
                }
            }
            command_file.push_str(&format!("echo FILE {}\n", ifile));
            command_file.push_str(&format!(
                "{}   \"{}\"\n",
                p.read_files_command_string, file_name
            ));
        }
        log_main.push_str(&format!("\n   readsCommandsFile:\n{}\n", command_file));

        // several files per mate without a command: built-in streaming "cat" with
        // per-file gzip auto-detection
        let command = (!builtin_cat).then(|| {
            (
                read_files_command_shell(p).to_string(),
                p.read_files_command_string.clone(),
            )
        });
        let mut reader = MultiFileRead::new(files, command);
        if !builtin_cat && !reader.files.is_empty() {
            // start the command now, to report a shell that cannot be run
            reader.open_next_file().map_err(|e| e.to_string())?;
        }
        streams.push(Box::new(std::io::BufReader::with_capacity(1 << 16, reader)));
    }
    Ok((streams, log_main))
}
