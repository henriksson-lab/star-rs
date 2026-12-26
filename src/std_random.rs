//! Bit-exact ports of the C++ standard-library random facilities STAR uses:
//! `std::mt19937` and `std::uniform_real_distribution<double>(0.0, 1.0)`.
//!
//! The distribution follows libstdc++'s `std::generate_canonical<double, 53>`
//! (two 32-bit draws, `(x1 + x2 * 2^32) / 2^64` computed in `double`, clamped
//! below 1.0). libc++ computes the same value except that it does not clamp a
//! result that rounds up to exactly 1.0; libstdc++ (Linux STAR builds) is the
//! reference here.

const N: usize = 624;
const M: usize = 397;
const MATRIX_A: u32 = 0x9908_b0df;
const UPPER_MASK: u32 = 0x8000_0000;
const LOWER_MASK: u32 = 0x7fff_ffff;

/// `std::mt19937`. `Clone` is used to reproduce C++ pass-by-value copies.
#[derive(Clone)]
pub struct Mt19937 {
    mt: Box<[u32; N]>,
    mti: usize,
}

impl std::fmt::Debug for Mt19937 {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Mt19937").field("mti", &self.mti).finish()
    }
}

impl PartialEq for Mt19937 {
    fn eq(&self, other: &Self) -> bool {
        self.mti == other.mti && self.mt[..] == other.mt[..]
    }
}

impl Default for Mt19937 {
    /// `std::mt19937::default_seed` is 5489.
    fn default() -> Self {
        Self::new(5489)
    }
}

impl Mt19937 {
    /// Equivalent to `std::mt19937 g; g.seed(seed);` (the seed is reduced
    /// modulo 2^32 by the standard).
    pub fn new(seed: u32) -> Self {
        let mut mt = Box::new([0u32; N]);
        mt[0] = seed;
        for i in 1..N {
            mt[i] = 1_812_433_253u32
                .wrapping_mul(mt[i - 1] ^ (mt[i - 1] >> 30))
                .wrapping_add(i as u32);
        }
        Mt19937 { mt, mti: N }
    }

    fn generate(&mut self) {
        let mt = &mut self.mt;
        for k in 0..N {
            let y = (mt[k] & UPPER_MASK) | (mt[(k + 1) % N] & LOWER_MASK);
            let mut v = mt[(k + M) % N] ^ (y >> 1);
            if y & 1 != 0 {
                v ^= MATRIX_A;
            }
            mt[k] = v;
        }
        self.mti = 0;
    }

    /// `operator()()`.
    pub fn next_u32(&mut self) -> u32 {
        if self.mti >= N {
            self.generate();
        }
        let mut y = self.mt[self.mti];
        self.mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        y
    }

    /// `std::uniform_real_distribution<double>(0.0, 1.0)(*this)` as
    /// implemented by libstdc++ (`generate_canonical<double, 53>`).
    pub fn uniform_real_0_1(&mut self) -> f64 {
        const R: f64 = 4_294_967_296.0; // 2^32
        let mut sum = 0.0f64;
        let mut tmp = 1.0f64;
        for _ in 0..2 {
            sum += self.next_u32() as f64 * tmp;
            tmp *= R;
        }
        let ret = sum / tmp;
        if ret >= 1.0 {
            // std::nextafter(1.0, 0.0)
            1.0 - f64::EPSILON / 2.0
        } else {
            ret
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mt19937_10000th_output_matches_standard() {
        // [rand.predef]: the 10000th consecutive invocation of a
        // default-constructed mt19937 produces 4123659995.
        let mut g = Mt19937::default();
        let mut v = 0;
        for _ in 0..10000 {
            v = g.next_u32();
        }
        assert_eq!(v, 4_123_659_995);
    }
}
