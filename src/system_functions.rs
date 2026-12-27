#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

/// `m`, or `linuxProcMemory()` now when `m` is empty (a5-3).
pub fn linux_proc_memory_or_now(m: &str) -> String {
    if m.is_empty() {
        systemfunctions_l6_linuxprocmemory()
    } else {
        m.to_string()
    }
}

#[doc = "Original `linuxProcMemory` at STAR/source/systemFunctions.cpp:6. Args: "]
pub fn systemfunctions_l6_linuxprocmemory() -> String {
    let input = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let mut out_string = String::new();
    for str1 in input.lines() {
        if str1.starts_with("VmPeak")
            || str1.starts_with("VmSize")
            || str1.starts_with("VmHWM")
            || str1.starts_with("VmRSS")
        {
            out_string += str1;
            out_string += "; ";
        }
    }
    out_string += "\n";
    out_string
}
