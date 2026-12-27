use std::io::{BufRead, BufReader, Read};
use std::path::Path;

const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Buffered read-input stream (one per mate). `Send` so that streams can be
/// handed to another thread.
pub type ReadStream = Box<dyn BufRead + Send>;

/// Read up to `GZIP_MAGIC.len()` bytes from `reader` without seeking (works on
/// pipes, FIFOs, process substitution and /dev/stdin), and return a reader that
/// yields exactly the original byte stream together with the gzip verdict.
fn peek_gzip<R: Read>(
    mut reader: R,
) -> std::io::Result<(bool, std::io::Chain<std::io::Cursor<Vec<u8>>, R>)> {
    let mut magic = [0u8; 2];
    let mut n = 0;
    while n < magic.len() {
        match reader.read(&mut magic[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    let is_gzip = n == magic.len() && magic == GZIP_MAGIC;
    Ok((
        is_gzip,
        std::io::Cursor::new(magic[..n].to_vec()).chain(reader),
    ))
}

/// Wrap any byte source into a buffered reader, transparently decompressing
/// gzip (detected by magic bytes, peeked without seeking).
pub fn bufread_auto_gzip<R: Read + Send + 'static>(reader: R) -> std::io::Result<ReadStream> {
    let (is_gzip, joined) = peek_gzip(reader)?;
    if is_gzip {
        Ok(Box::new(BufReader::with_capacity(
            1 << 16,
            flate2::read::MultiGzDecoder::new(joined),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 16, joined)))
    }
}

pub fn read_bytes_auto_gzip(path: impl AsRef<Path>) -> std::io::Result<Vec<u8>> {
    let file = std::fs::File::open(path)?;
    let expected_len = file
        .metadata()
        .ok()
        .filter(|m| m.is_file())
        .map(|m| m.len() as usize);
    let (is_gzip, mut joined) = peek_gzip(file)?;
    let mut contents = Vec::new();
    if is_gzip {
        let mut decoder = flate2::read::MultiGzDecoder::new(joined);
        decoder.read_to_end(&mut contents)?;
    } else {
        if let Some(len) = expected_len {
            contents.reserve(len);
        }
        joined.read_to_end(&mut contents)?;
        if let Some(len) = expected_len
            && contents.len() != len
        {
            return Err(std::io::Error::new(
                std::io::ErrorKind::UnexpectedEof,
                "file length changed while reading",
            ));
        }
    }
    Ok(contents)
}

pub fn read_to_string_auto_gzip(path: impl AsRef<Path>) -> std::io::Result<String> {
    Ok(bytes_to_string_lossy(read_bytes_auto_gzip(path)?))
}

/// Text file read as bytes (C++ getline does not care about encoding);
/// invalid UTF-8 becomes U+FFFD (CORE-D9) instead of a "could not open" error.
pub fn read_to_string_lossy(path: impl AsRef<Path>) -> std::io::Result<String> {
    Ok(bytes_to_string_lossy(std::fs::read(path)?))
}

/// `String::from_utf8_lossy` without a copy when the bytes are valid UTF-8.
pub fn bytes_to_string_lossy(bytes: Vec<u8>) -> String {
    match String::from_utf8(bytes) {
        Ok(text) => text,
        Err(err) => String::from_utf8_lossy(err.as_bytes()).into_owned(),
    }
}

pub fn open_bufread_auto_gzip(path: impl AsRef<Path>) -> std::io::Result<ReadStream> {
    bufread_auto_gzip(std::fs::File::open(path)?)
}

/// C `isspace` in the "C" locale: space, \t, \n, \v, \f, \r. This is what
/// C++ `operator>>` and `getline`-then-`>>` split on; unlike
/// `char::is_whitespace` it never matches non-ASCII characters (U+00A0,
/// U+2009, ...), and unlike `u8::is_ascii_whitespace` it matches \v.
#[inline]
pub fn is_c_space(c: char) -> bool {
    matches!(c, ' ' | '\t' | '\n' | '\x0B' | '\x0C' | '\r')
}

/// Byte version of [`is_c_space`].
#[inline]
pub fn is_c_space_byte(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0B | 0x0C | b'\r')
}

/// Iterator returned by [`CWhitespace::split_c_whitespace`].
pub type CSplitWhitespace<'a> =
    std::iter::Filter<std::str::Split<'a, fn(char) -> bool>, fn(&&str) -> bool>;

/// Whitespace tokenizing with C++ stream (`>>`) semantics, see [`is_c_space`].
pub trait CWhitespace {
    fn split_c_whitespace(&self) -> CSplitWhitespace<'_>;
}

impl CWhitespace for str {
    fn split_c_whitespace(&self) -> CSplitWhitespace<'_> {
        fn non_empty(s: &&str) -> bool {
            !s.is_empty()
        }
        self.split(is_c_space as fn(char) -> bool)
            .filter(non_empty as fn(&&str) -> bool)
    }
}
