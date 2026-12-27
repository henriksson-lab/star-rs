#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `timeMonthDayTime` at STAR/source/TimeFunctions.cpp:4. Args: "]
pub fn timefunctions_l4_timemonthdaytime() -> String {
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_secs() as libc::time_t)
        .unwrap_or_default();
    format_local_time_month_day_time(now)
}

/// `t`, or the current time when `t` is empty: callers that log later
/// (Solo) take the time at the moment they write the line (a5-3).
pub fn time_month_day_time_or_now(t: &str) -> String {
    if t.is_empty() {
        timefunctions_l4_timemonthdaytime()
    } else {
        t.to_string()
    }
}

#[doc = "Original `timeMonthDayTime` at STAR/source/TimeFunctions.cpp:14. Args: rawTime: time_t"]
pub fn timefunctions_l14_timemonthdaytime(raw_time: libc::time_t) -> String {
    format_local_time_month_day_time(raw_time)
}

#[cfg(not(windows))]
pub fn format_local_time_month_day_time_impl(raw_time: libc::time_t) -> String {
    format_local_time(raw_time, c"%b %d %H:%M:%S")
}

/// C `asctime(localtime(&raw_time))`, including the trailing newline
/// (e.g. "Sat Dec  6 18:29:47 2026\n").
pub fn asctime_local(raw_time: libc::time_t) -> String {
    #[cfg(not(windows))]
    let text = format_local_time(raw_time, c"%a %b %e %H:%M:%S %Y");
    #[cfg(windows)]
    let text = {
        use chrono::{Local, TimeZone};
        match Local.timestamp_opt(raw_time as i64, 0).single() {
            Some(local_time) => local_time.format("%a %b %e %H:%M:%S %Y").to_string(),
            None => String::new(),
        }
    };
    text + "\n"
}

#[cfg(not(windows))]
fn format_local_time(raw_time: libc::time_t, format: &std::ffi::CStr) -> String {
    let mut tm = std::mem::MaybeUninit::<libc::tm>::uninit();
    let tm = unsafe {
        if libc::localtime_r(&raw_time, tm.as_mut_ptr()).is_null() {
            return String::new();
        }
        tm.assume_init()
    };

    let mut buf = [0 as libc::c_char; 32];
    let len = unsafe {
        libc::strftime(
            buf.as_mut_ptr(),
            buf.len(),
            format.as_ptr(),
            &tm,
        )
    };
    if len == 0 {
        return String::new();
    }

    unsafe { std::ffi::CStr::from_ptr(buf.as_ptr()) }
        .to_string_lossy()
        .into_owned()
}

#[cfg(windows)]
pub fn format_local_time_month_day_time_impl(raw_time: libc::time_t) -> String {
    use chrono::{Local, TimeZone};

    let timestamp = raw_time as i64;
    match Local.timestamp_opt(timestamp, 0).single() {
        Some(local_time) => local_time.format("%b %d %H:%M:%S").to_string(),
        None => String::new(),
    }
}
