// Opt into mimalloc with `--features mimalloc` when allocator throughput is
// more important than matching STAR's resident set size.
#[cfg(feature = "mimalloc")]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() {
    let code = match star_rs::cli::cli_args_os() {
        Ok(args) => star_rs::cli::run_cli_binary(&args),
        Err(err) => {
            star_rs::cli::report_fatal_error(&star_rs::cli::CliContext::default(), &err)
        }
    };
    std::process::exit(code);
}
