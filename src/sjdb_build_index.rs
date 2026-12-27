#![allow(non_snake_case)]
#![allow(non_camel_case_types)]
#![allow(unused_imports)]

use crate::*;

#[doc = "Original `sjdbBuildIndex` at STAR/source/sjdbBuildIndex.cpp:16. Args: P: Parameters, Gsj: char, G: char, SA: PackedArray, SA2: PackedArray, SAi: PackedArray, mapGen: Genome, mapGen1: Genome"]
pub fn sjdbbuildindex_l16_sjdbbuildindex(
    p: &crate::parameters_chimeric::Parameters,
    gsj: &mut Vec<u8>,
    // Genome buffer that replaces `map_gen.g`; pass an empty Vec to insert
    // in place.
    g: &mut Vec<u8>,
    map_gen: &mut crate::genome::Genome,
    map_gen1: &crate::genome::Genome,
) -> Result<crate::parameters_chimeric::SjdbBuildIndexResult, String> {
    let mut result = crate::parameters_chimeric::SjdbBuildIndexResult::default();
    if map_gen.sjdb_n == 0 {
        return Ok(result);
    }

    result.log_main.push_str(&format!(
        "{} ..... inserting junctions into the genome indices\n",
        timefunctions_l4_timemonthdaytime()
    ));

    // C++ uint64 arithmetic (u32 overflows for >2^32 junction bases).
    let n_gsj = map_gen.sjdb_length as u64 * map_gen.sjdb_n as u64;
    result.n_gsj = n_gsj;
    let needed = n_gsj as usize * 2 + 1;
    if gsj.len() < needed {
        gsj.resize(needed, GENOME_SPACING_CHAR);
    }
    for ii in 1..=map_gen.sjdb_n as usize {
        gsj[ii * map_gen.sjdb_length as usize - 1] = GENOME_SPACING_CHAR;
    }
    gsj[n_gsj as usize * 2] = GENOME_SPACING_CHAR;

    for ii in 0..n_gsj as usize {
        let value = gsj[ii];
        gsj[n_gsj as usize * 2 - 1 - ii] = if value < 4 { 3 - value } else { value };
    }

    let mut g1c = vec![0_u8; n_gsj as usize * 2 + 1];
    sequencefuns_l4_complementseqnumbers(gsj, &mut g1c, n_gsj * 2 + 1);

    let mut old_sj_ind = vec![0_u32; map_gen1.sjdb_n as usize];
    let n_indices_sj1 = map_gen.sjdb_length;
    let mut ind_array: Vec<[u64; 2]> = Vec::new();
    let mut sj_new = 0_u64;

    // STAR's sjdbBuildIndex parallelizes this loop with
    // `#pragma omp parallel for schedule(dynamic,1000) reduction(+:sjNew)`.
    // Each outer iteration is independent except for the `sjNew` reduction
    // and an `old_sj_ind[sjdb_ind] = isj1` write that only fires when
    // map_gen1.sjdb_n > 0 (i.e. when re-indexing on top of an existing
    // genome). Collect per-iteration results in isj order and merge.
    let n_outer = 2 * map_gen.sjdb_n as u32;
    let sjdb_n = map_gen.sjdb_n;
    let sjdb_length = map_gen.sjdb_length;
    let n_sa_search_high = map_gen.n_sa.saturating_sub(1);
    let n_threads = std::cmp::max(1, p.run_thread_n as usize);

    // sjdbBuildIndex.cpp:49-102: one preallocated indArray (nIndicesSJ1
    // entries per junction position); each iteration fills its own slice and
    // marks skipped positions, then the array is compacted in place (in isj,
    // istart order, as in C++).
    const SKIPPED: u64 = u64::MAX;
    type IterOut = (u64, Option<(usize, u32)>);
    let n_per = n_indices_sj1 as usize;

    let compute_one = |isj: u32, slot: &mut [[u64; 2]]| -> IterOut {
        let isj1 = if isj < sjdb_n {
            isj
        } else {
            2 * sjdb_n - 1 - isj
        };
        let sjdb_ind = if map_gen1.sjdb_n == 0 {
            -1
        } else {
            binarysearch2_l3_binarysearch2(
                map_gen.sjdb_start[isj1 as usize],
                map_gen.sjdb_end[isj1 as usize],
                &map_gen1.sjdb_start,
                &map_gen1.sjdb_end,
                map_gen1.sjdb_n as i32,
            )
        };
        for e in slot.iter_mut() {
            e[1] = SKIPPED;
        }
        if sjdb_ind < 0 {
            for (istart, e) in slot.iter_mut().enumerate() {
                let seq_offset = isj as u64 * sjdb_length as u64 + istart as u64;
                if gsj[seq_offset as usize] > 3 {
                    continue;
                }
                let mut l = 0_u64;
                let sa_index = suffixarrayfuns_l297_suffixarraysearch1(
                    map_gen,
                    [&gsj[..], &g1c[..]],
                    seq_offset as u64,
                    10000,
                    u64::MAX,
                    true,
                    0,
                    n_sa_search_high,
                    &mut l,
                );
                *e = [sa_index, seq_offset];
            }
            (1, None)
        } else if (sjdb_ind as usize) < old_sj_ind.len() {
            (0, Some((sjdb_ind as usize, isj1)))
        } else {
            (0, None)
        }
    };

    ind_array.resize(n_outer as usize * n_per, [0, SKIPPED]);
    let per_iter: Vec<IterOut> = if n_per == 0 {
        Vec::new()
    } else if n_threads <= 1 || n_outer <= 1 {
        ind_array
            .chunks_mut(n_per)
            .enumerate()
            .map(|(isj, slot)| compute_one(isj as u32, slot))
            .collect()
    } else {
        use rayon::iter::IndexedParallelIterator;
        use rayon::iter::ParallelIterator;
        use rayon::slice::ParallelSliceMut;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n_threads)
            .build()
            .map_err(|e| e.to_string())?;
        pool.install(|| {
            ind_array
                .par_chunks_mut(n_per)
                .enumerate()
                .map(|(isj, slot)| compute_one(isj as u32, slot))
                .collect()
        })
    };

    ind_array.retain(|e| e[1] != SKIPPED);
    for (inc, write) in per_iter.into_iter() {
        sj_new += inc;
        if let Some((sjdb_ind, isj1)) = write {
            old_sj_ind[sjdb_ind] = isj1;
        }
    }
    sj_new /= 2;
    result.sj_new = sj_new;
    result.log_main.push_str(&format!(
        "{}   Finished SA search: number of new junctions={}, old junctions={}\n",
        timefunctions_l4_timemonthdaytime(),
        sj_new,
        map_gen.sjdb_n as u64 - sj_new
    ));

    // funCompareUintAndSuffixes orders by (SA index, suffix up to the spacer,
    // position): a total order in which distinct entries (distinct positions)
    // never compare equal, so the sorted permutation is unique and an unstable
    // in-place sort (C++ qsort) gives the same order as a stable one. Self
    // comparison is mapped to Equal (C++ returns -1 there).
    ind_array.sort_unstable_by(|a, b| {
        if a[1] == b[1] {
            return std::cmp::Ordering::Equal;
        }
        let cmp = funcompareuintandsuffixes_l6_funcompareuintandsuffixes(a, b, gsj);
        cmp.cmp(&0)
    });
    let n_ind = ind_array.len() as u32;
    result.n_ind = n_ind;
    result.log_main.push_str(&format!(
        "{}   Finished sorting SA indicesL nInd={}\n",
        timefunctions_l4_timemonthdaytime(),
        n_ind
    ));

    map_gen.n_genome = map_gen.chr_start[map_gen.n_chr_real as usize] + n_gsj as u64;
    map_gen.n_sa += n_ind as u64;

    let mut gstrand_bit1 = ((map_gen.n_genome as f64).ln() / 2.0_f64.ln()).floor() as u32 + 1;
    if gstrand_bit1 < 32 {
        gstrand_bit1 = 32;
    }
    result.log_main.push_str(&format!(
        "Genome size with junctions={}  {}   {}\n",
        map_gen.n_genome, map_gen.chr_start[map_gen.n_chr_real as usize], n_gsj
    ));
    result.log_main.push_str(&format!(
        "GstrandBit1={}   GstrandBit={}\n",
        gstrand_bit1, map_gen.gstrand_bit
    ));
    if gstrand_bit1 > map_gen.gstrand_bit {
        return Err("EXITING because of FATAL ERROR: cannot insert junctions on the fly because of strand GstrandBit problem\nSOLUTION: please contact STAR author at https://groups.google.com/forum/#!forum/rna-star\n".to_string());
    }

    // sjdbBuildIndex.cpp:125,289-290 merges into one buffer (SA2) that holds
    // the old SA at its tail. Here the old SA stays at the front of the same
    // Vec, which grows to the new length (within the capacity reserved at
    // genomeGenerate / genome load, so no second SA is allocated), and the
    // merge runs back to front: the write position isa2 never falls below
    // the read position isa, and writePacked only changes the bits of entry
    // isa2, so unread entries (< isa2) are never overwritten.
    let n_sa_old = map_gen1.n_sa;
    let word_length = map_gen.gstrand_bit as u64 + 1;
    if map_gen.sa_packed.word_length != word_length || map_gen.sa_packed.length < n_sa_old {
        return Err(format!(
            "EXITING because of FATAL ERROR: inconsistent suffix array before junction insertion: word length {} (expected {}), length {} (expected >= {})\n",
            map_gen.sa_packed.word_length, word_length, map_gen.sa_packed.length, n_sa_old
        ));
    }
    packedarray_l8_packedarray_definebits(&mut map_gen.sa_packed, word_length, map_gen.n_sa);
    let new_len_byte = map_gen.sa_packed.length_byte as usize;
    if map_gen.sa_packed.char_array.len() < new_len_byte {
        map_gen.sa_packed.char_array.resize(new_len_byte, 0);
    }

    let n_gsj_new = sj_new * map_gen.sjdb_length as u64;
    let n2bit = 1_u64 << map_gen.gstrand_bit;
    let strand_mask = !n2bit;
    let chr_start_sj = map_gen.chr_start[map_gen.n_chr_real as usize];
    let sjdb_length_u = map_gen.sjdb_length as u64;
    let n_genome_new = map_gen.n_genome;
    let new_entry = |ind1: u64| -> u64 {
        if ind1 < n_gsj {
            ind1 + chr_start_sj
        } else {
            (ind1 - n_gsj) | n2bit
        }
    };
    let old_entry = |mut ind1: u64| -> u64 {
        if (ind1 & n2bit) > 0 {
            let mut ind1s = map_gen1.n_genome - (ind1 & strand_mask);
            if ind1s >= chr_start_sj {
                let sj1 = ((ind1s - chr_start_sj) / sjdb_length_u) as usize;
                let old = old_sj_ind.get(sj1).copied().unwrap_or(sj1 as u32) as i64 - sj1 as i64;
                ind1s = (ind1s as i64 + old * sjdb_length_u as i64) as u64;
                ind1 = (n_genome_new - ind1s) | n2bit;
            } else {
                ind1 += n_gsj_new;
            }
        } else if ind1 >= chr_start_sj {
            let sj1 = ((ind1 - chr_start_sj) / sjdb_length_u) as usize;
            let old = old_sj_ind.get(sj1).copied().unwrap_or(sj1 as u32) as i64 - sj1 as i64;
            ind1 = (ind1 as i64 + old * sjdb_length_u as i64) as u64;
        }
        ind1
    };

    // Forward order (C++): for each old isa, the new entries with
    // indArray[0]==isa, then the old entry; then the remaining new entries.
    // Here the same sequence is written from the end.
    let sa = &mut map_gen.sa_packed;
    let mut isj = ind_array.len();
    let mut isa2 = map_gen.n_sa;
    while isj > 0 && ind_array[isj - 1][0] >= n_sa_old {
        isj -= 1;
        isa2 -= 1;
        packedarray_l17_packedarray_writepacked(sa, isa2, new_entry(ind_array[isj][1]));
    }
    for isa in (0..n_sa_old).rev() {
        let ind1 = old_entry(packedarray_h18_packedarray_index(sa, isa));
        isa2 -= 1;
        packedarray_l17_packedarray_writepacked(sa, isa2, ind1);
        while isj > 0 && ind_array[isj - 1][0] == isa {
            isj -= 1;
            isa2 -= 1;
            packedarray_l17_packedarray_writepacked(sa, isa2, new_entry(ind_array[isj][1]));
        }
    }
    if isj != 0 || isa2 != 0 {
        return Err("EXITING because of FATAL ERROR: inconsistent junction insertion into the suffix array\n".to_string());
    }
    result.log_main.push_str(&format!(
        "{}   Finished inserting junction indices\n",
        timefunctions_l4_timemonthdaytime()
    ));

    if !map_gen.sai_packed.char_array.is_empty() && !map_gen.genome_sa_index_start.is_empty() {
        for i_l in 0..map_gen.p_ge.g_saindex_nbases {
            let mut i_sj = 0_usize;
            let start = map_gen.genome_sa_index_start[i_l as usize];
            let end = map_gen.genome_sa_index_start[i_l as usize + 1];
            let mut ind0 = start.saturating_sub(1);
            for ii in start..end {
                let i_sa1 = packedarray_h18_packedarray_index(&map_gen.sai_packed, ii as u64);
                let i_sa2 = i_sa1 & map_gen.sai_mark_nmask & !map_gen.sai_mark_absent_mask_c;
                if i_sj < ind_array.len() && (i_sa1 & map_gen.sai_mark_absent_mask_c) > 0 {
                    let i_sj1 = i_sj;
                    let mut ind1 = suffixarrayfuns_l397_funcalcsai(
                        &gsj[ind_array[2 * 0.min(ind_array.len())][1] as usize..],
                        0,
                    );
                    if i_sj < ind_array.len() {
                        ind1 = suffixarrayfuns_l397_funcalcsai(
                            &gsj[ind_array[i_sj][1] as usize..],
                            i_l,
                        );
                    }
                    while i_sj < ind_array.len()
                        && ind1 < (ii - start) as i64
                        && ind_array[i_sj][0].wrapping_sub(1) < i_sa2
                    {
                        i_sj += 1;
                        if i_sj < ind_array.len() {
                            ind1 = suffixarrayfuns_l397_funcalcsai(
                                &gsj[ind_array[i_sj][1] as usize..],
                                i_l,
                            );
                        }
                    }
                    if i_sj < ind_array.len() && ind1 == (ii - start) as i64 {
                        let value = ind_array[i_sj][0].wrapping_sub(1) + i_sj as u64 + 1;
                        packedarray_l17_packedarray_writepacked(
                            &mut map_gen.sai_packed,
                            ii as u64,
                            value,
                        );
                        for ii0 in ind0 + 1..ii {
                            packedarray_l17_packedarray_writepacked(
                                &mut map_gen.sai_packed,
                                ii0 as u64,
                                value | map_gen.sai_mark_absent_mask_c,
                            );
                        }
                        i_sj += 1;
                        ind0 = ii;
                    } else {
                        i_sj = i_sj1;
                    }
                } else {
                    // STAR's C++ does `indArray[2*iSJ]-1+1` in u64; the -1+1 wraps around
                    // at 0 and the net effect equals `indArray[2*iSJ]`. Saturating arithmetic
                    // breaks at 0, so use the raw value directly.
                    while i_sj < ind_array.len() && ind_array[i_sj][0] < i_sa2 {
                        i_sj += 1;
                    }
                    while i_sj < ind_array.len() && ind_array[i_sj][0] == i_sa2 {
                        if suffixarrayfuns_l397_funcalcsai(&gsj[ind_array[i_sj][1] as usize..], i_l)
                            >= (ii - start) as i64
                        {
                            break;
                        }
                        i_sj += 1;
                    }
                    packedarray_l17_packedarray_writepacked(
                        &mut map_gen.sai_packed,
                        ii as u64,
                        i_sa1 + i_sj as u64,
                    );
                    for ii0 in ind0 + 1..ii {
                        packedarray_l17_packedarray_writepacked(
                            &mut map_gen.sai_packed,
                            ii0 as u64,
                            (i_sa2 + i_sj as u64) | map_gen.sai_mark_absent_mask_c,
                        );
                    }
                    ind0 = ii;
                }
            }
        }

        for pair in &ind_array {
            let mut ind1 = 0_i64;
            for i_l in 0..map_gen.p_ge.g_saindex_nbases {
                let gg = gsj[pair[1] as usize + i_l as usize] as u32;
                ind1 <<= 2;
                if gg > 3 {
                    for i_l1 in i_l..map_gen.p_ge.g_saindex_nbases {
                        ind1 += 3;
                        let mut ind2 = map_gen.genome_sa_index_start[i_l1 as usize] as i64 + ind1;
                        while ind2 >= 0 {
                            if (packedarray_h18_packedarray_index(&map_gen.sai_packed, ind2 as u64)
                                & map_gen.sai_mark_absent_mask_c)
                                == 0
                            {
                                break;
                            }
                            ind2 -= 1;
                        }
                        if ind2 >= 0 {
                            let old =
                                packedarray_h18_packedarray_index(&map_gen.sai_packed, ind2 as u64);
                            packedarray_l17_packedarray_writepacked(
                                &mut map_gen.sai_packed,
                                ind2 as u64,
                                old | map_gen.sai_mark_nmask_c,
                            );
                        }
                        ind1 <<= 2;
                    }
                    break;
                } else {
                    ind1 += gg as i64;
                }
            }
        }
    }
    result.log_main.push_str(&format!(
        "{}   Finished SAi\n",
        timefunctions_l4_timemonthdaytime()
    ));

    map_gen.sa_packed.array_allocated = true;
    map_gen.n_sa_byte = map_gen.sa_packed.length_byte;
    map_gen.sj_gstart = map_gen.chr_start[map_gen.n_chr_real as usize];
    drop(ind_array);
    let g_start = map_gen.chr_start[map_gen.n_chr_real as usize] as usize;
    // A non-empty `g` replaces the genome (caller-supplied buffer); an empty
    // `g` inserts the junction sequences into `map_gen.g` in place, like C++
    // (no copy of the genome).
    if !g.is_empty() {
        map_gen.g = std::mem::take(g);
    }
    let g = &mut map_gen.g;
    if g.len() < g_start + n_gsj as usize {
        g.resize(g_start + n_gsj as usize, GENOME_SPACING_CHAR);
    }
    g[g_start..g_start + n_gsj as usize].copy_from_slice(&gsj[..n_gsj as usize]);
    Ok(result)
}
