//! Module for parsing and handling SAM alignment records.
//! Provides access to methods specific to flags, CIGAR strings, and tags,
//! as well as methods that act on combinations of values.

// modules
pub mod chrom;
pub mod cigar;
pub mod tags;
pub mod junction;
pub mod qual;

// dependencies
use std::str::from_utf8_unchecked;
use rust_htslib::bam::{Record as BamRecord, HeaderView};
use crate::genome::Chroms;
use crate::sam::SamRecord;
use crate::sam::junction::{Junction, JunctionStrands, JunctionType};
use crate::bam::cigar::{get_clip_left, get_clip_right};
use crate::bam::qual::qual_to_string;
use crate::sequence::rc_acgtn_str;

/// Describe a junction between two alignments from a pair of SamRecords from the
/// same read. The alignments should be in 5' to 3' order on the read such that
/// aln5 is 5' of aln3. The alignments are typically but not necessarily adjacent
/// in the query read. No re-orientation of the nodes is performed yet.
pub fn get_junction(
    aln5:  &BamRecord, 
    aln3:  &BamRecord, 
    aln0:  &BamRecord, // an aln with SEQ and QUAL
    chroms: &Chroms, 
    header_view: &HeaderView
) -> Junction {

    // collect data on the read and alignments
    let read_len   = aln0.seq_len();
    let is_reverse5 = aln5.is_reverse();
    let is_reverse3 = aln3.is_reverse();
    let strands = match (is_reverse5, is_reverse3) {
        (false, false) => JunctionStrands::ForwardForward,
        (false, true)  => JunctionStrands::ForwardReverse,
        (true, false)  => JunctionStrands::ReverseForward,
        (true, true)   => JunctionStrands::ReverseReverse,
    };

    // define the nodes at the innermost junction positions
    let chrom5_bytes = header_view.tid2name(aln5.tid() as u32);
    let chrom5 = unsafe { from_utf8_unchecked(&chrom5_bytes) };
    let chrom3_bytes = header_view.tid2name(aln3.tid() as u32);
    let chrom3 = unsafe { from_utf8_unchecked(&chrom3_bytes) };
    let pos1_5 = if is_reverse5 { aln5.pos() + 1 } else { aln5.cigar().end_pos() };
    let pos1_3 = if is_reverse3 { aln3.cigar().end_pos() } else { aln3.pos() + 1 }; 
    let node_aln5_end3 = SamRecord::pack_signed_node( // the 3' end of the 5' alignment
        chrom5, 
        pos1_5 as u32, 
        is_reverse5, 
        chroms
    );
    let node_aln3_end5 = SamRecord::pack_signed_node( // the 5' end of the 3' alignment
        chrom3, 
        pos1_3 as u32, 
        is_reverse3, 
        chroms
    );
    let node_aln5_end3_abs= node_aln5_end3.abs();
    let node_aln3_end5_abs= node_aln3_end5.abs();

    // determine the offset/overlap between the two alignments
    // + offset = insertion, - offset = microhomology overlap
    let jxn_clip5 = if is_reverse5 {
        get_clip_left(aln5) as usize
    } else {
        get_clip_right(aln5) as usize
    };
    let jxn_clip3 = if is_reverse3 {
        get_clip_right(aln3) as usize
    } else {
        get_clip_left(aln3) as usize
    };
    let offset = jxn_clip5 as isize + jxn_clip3 as isize - read_len as isize;

    // determine the read bases corresponding to the insertion or microhomology
    // inserted bases can only be provided by the read, not reference bases
    // seq leaves in the orientation of the original read and thus two reads that
    // sequenced the same junction will have seq values that are reverse complements
    let (mut jxn_seq, mut jxn_qual) = ("", ""); // a blunt joint
    let seq0_bytes = aln0.seq().as_bytes();
    let seq0 = unsafe { from_utf8_unchecked(&seq0_bytes) };
    let mut qual0 = qual_to_string(aln0);
    let seq0 = if is_reverse5 != aln0.is_reverse() {
        qual0 = qual0.chars().rev().collect();
        rc_acgtn_str(seq0)
    } else {
        seq0.to_string()
    };
    if offset > 0 { // inserted bases
        let range = if is_reverse5 {
            jxn_clip5 - offset as usize .. jxn_clip5
        } else {
            let start = read_len - jxn_clip5;
            start .. start + offset as usize
        };
        (jxn_seq, jxn_qual) = (&seq0[range.clone()], &qual0[range])
    } else if offset < 0 { // microhomology overlap
        let offset_abs = (-offset) as usize;
        let range = if is_reverse5 {
            jxn_clip5 .. jxn_clip5 + offset_abs
        } else {
            let start = read_len - jxn_clip5 - offset_abs;
            start .. start + offset_abs
        };
        (jxn_seq, jxn_qual) = (&seq0[range.clone()], &qual0[range])
    }
    let (jxn_seq, jxn_qual) = if offset != 0 && is_reverse5 {
        (rc_acgtn_str(jxn_seq), jxn_qual.chars().rev().collect())
    } else {
        (jxn_seq.to_string(), jxn_qual.to_string())
    };

    // determine the junction type
    let jxn_type = if chrom5 != chrom3 {
        JunctionType::Translocation
    } else if is_reverse5 != is_reverse3 {
        JunctionType::Inversion
    } else {
        if is_reverse5 {
            if node_aln3_end5_abs < node_aln5_end3_abs {
                JunctionType::Deletion
            } else {
                JunctionType::Duplication
            }
        } else {
            if node_aln5_end3_abs < node_aln3_end5_abs {
                JunctionType::Deletion // thus includes a 0-bp deletion (with an insertion)
            } else {
                JunctionType::Duplication // thus includes a 1-bp duplication
            }
        }
    };

    // determine the structural variant size of same-chromosome junctions
    let sv_size = match jxn_type {
        JunctionType::Translocation => 0,
        _ => (node_aln3_end5_abs - node_aln5_end3_abs).abs() as u32,
    };

    // return the junction
    Junction{
        node_aln5_end3,
        node_aln3_end5,
        is_canonical: node_aln5_end3_abs <= node_aln3_end5_abs,
        was_flipped:  false,
        jxn_type, 
        strands,
        sv_size,
        offset: offset as i16,
        jxn_seq,
        jxn_qual,
    }
}
