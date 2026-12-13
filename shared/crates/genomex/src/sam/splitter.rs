//! Convert large SV-scale indels in minimap2 CIGAR strings/cs tags into split 
//! alignments. Short/mismatched M spans with minimal support inside a large 
//! indel are dropped. When an input minimap2 alignment is split, the following 
//! values are updated:
//!     - supplementary FLAG bit set (distal split alignment)
//!     - POS (distal split alignment)
//!     - CIGAR (both flanking alignments)
//!     - cs:Z: TAG (difference string, both flanking alignments)
//!     - AS:i: TAG (aln score, both flanking alignments)
//!     - de:f: TAG (divergence, both flanking alignments)
//!     - SA:Z: TAG (supplemental alignments `(rname,pos,strand,CIGAR,mapQ,NM;)+`, all read alignments)
//!     - <distal_split_tag>:A:1 TAG (distal split alignment)
//! RNAME, FLAG strand bits, etc. remain the same regardless of splitting.

// imports
use std::error::Error;
use std::str::from_utf8_unchecked;
use rammap::{DpScoring, encode_nt4};
use crate::sam::{SamRecord, flag, cigar, qual, tags};
use crate::sequence::Faidx;

// constants
const PC_OFFSET: usize = 2;
const ID_OFFSET: usize = 1;

/// One operation in a cs:Z: tag or CIGAR string.
#[derive(Clone)]
struct MatchOp {
    /// UTF-8 byte as appropriate for cs tag or CIGAR.
    op:     u8,
    /// Always filled.
    op_len: usize,
    /// Only filled for cs tag operations `*+-`.
    op_val: Vec<u8>,
}

/// Different types of chunks, i.e., segments of reference-oriented alns.
#[derive(Clone, PartialEq)]
enum ReadChunkType {
    /// All alignments start with a left clip, possibly of length 0.
    LeftClip,
    /// Chunks retained as-is with only matches, mismatches, and small indels.
    RetainedAsIs,
    /// Indel chunks that are dropped during splitting into two alignments that 
    /// have any large deletion or insertion >= `min_sv_len`. Any LargeIndel is 
    /// always flanked by two RetainedAsIs chunks.
    LargeIndel,
    /// All alignments end with a right clip, possibly of length 0.
    RightClip,
}

/// One portion of the working reference-oriented aln from left to right.
#[derive(Clone)]
struct ReadChunk {
    chunk_type: ReadChunkType,
    qry_pos0:   usize,
    ref_pos0:   usize,
    qry_bases:  Vec<u8>,
    ref_bases:  Vec<u8>,
    cs_ops:     Vec<MatchOp>,
    cigar_ops:  Vec<MatchOp>,
}

/// A tool for spliting reference-oriented read at large indels.
pub struct LargeIndelSplitter {
    min_sv_len:       usize, // user-settable options
    min_chunk_score:  i32,
    distal_split_tag: String,
    dp_scoring:       DpScoring,
    faidx: Faidx, // tool dervied from user option
    read_len: usize, // constant over all alignments of a read
    qry_pos0: usize, // trackers used during cs tag parsing
    ref_pos0: usize,
    in_large_indel: bool,
    read_chunks: Vec<ReadChunk>, // portions of the read alignment, left to right 
    last_chunk_i0:  usize,
    pending_indel:  Option<ReadChunk>, // buffer before we know if DI runs are large indels
    n_large_indels: usize, // 0..many for a given aln
    cs_op:  u8, // cs string parsing buffers
    op_val: Vec<u8>,
}
impl LargeIndelSplitter {
    /* -------------------------------------------------------------------------
       initialization
    ------------------------------------------------------------------------- */
    /// Initialize a large indel splitter. 
    /// 
    /// Setting `min_sv_len` to 0 suppresses splitting; all alns will be returned 
    /// unchanged by `split_large_indels`.
    /// 
    /// `min_aln_len` suppresses too-small alignment chunks after splitting; if
    /// indel alignment splitting would result in pattern 
    /// `aln:large-indel:short-aln:large-indel:aln`, it is collapsed to a single 
    /// large indel by merging `large-indel:short-aln:large-indel` to yield
    /// `aln:large-indel:aln`. The parameter is applied via the alignment score
    /// such that a `min_aln_len` of 20 requires a net alignment score of 
    /// `20 * preset.match_score`, i.e., base mismatches will require more total 
    /// alignment bases to achieve the required score.
    /// 
    /// Tag `distal_split_tag` is added to new alignments created 3' to a large
    /// indel split from a CIGAR string, e.g., `xy:A:1` for `['x', 'y']`. 
    /// 
    /// If `use_map_hifi` is set, the minimap2 MapHiFi/map-hifi preset is used 
    /// for alignment extension and scoring, otherwise the LrHq/lr:hq scoring  
    /// scheme is used. 
    pub fn new(
        min_sv_len: usize, 
        min_aln_len: i32, 
        distal_split_tag: [char; 2],
        use_map_hifi: bool,
        genome_fasta: &str,
    ) -> LargeIndelSplitter {
        let dp_scoring = match use_map_hifi {
            // MapHiFi/map-hifi preset as defined by minimap2
            true  => DpScoring { match_score: 1, mismatch: 4, gap_open: 6, gap_extend: 2, gap_open2: 26, gap_extend2: 1 },
            // LrHq/lr:hq preset as defined by minimap2
            false => DpScoring { match_score: 2, mismatch: 4, gap_open: 4, gap_extend: 2, gap_open2: 24, gap_extend2: 1 },
        };
        let min_chunk_score = min_aln_len * dp_scoring.match_score;
        LargeIndelSplitter{
            min_sv_len,
            min_chunk_score,
            distal_split_tag: format!("{}{}:A:", distal_split_tag[0], distal_split_tag[1]),
            dp_scoring,
            faidx: Faidx::new(genome_fasta),
            read_len: 0,
            qry_pos0: 0,
            ref_pos0: 0,
            in_large_indel: false,
            read_chunks: Vec::with_capacity(100),
            last_chunk_i0:  0,
            pending_indel:  None,
            n_large_indels: 0,
            cs_op: 0,
            op_val: Vec::with_capacity(10_000), // for potentially large indels
        }
    }

    /* -------------------------------------------------------------------------
       main function to split all alignments from a single read
    ------------------------------------------------------------------------- */
    /// Process read alignments one at a time. Split each at large indels as
    /// defined by `min_sv_len`. Append distal split alignments to the end of the
    /// alignments array for subsequent sorting downstream by caller.
    pub fn split_large_indels(
        &mut self, 
        mut alns: Vec<SamRecord>, 
    ) -> Vec<SamRecord> {

        // check for something to do
        if self.min_sv_len == 0 { return alns } // large indel splitting suppressed by user
        self.read_len = alns[0].seq.len();
        let mut split_alns: Vec<SamRecord> = Vec::new();  
        for aln in &mut alns {
            if aln.flag.check_all(flag::UNMAPPED) { return alns }
            let Some(cs) = aln.get_tag_value("cs:Z:") else { continue };
            let max_cs_ops = cs.len() / 2;

            // parse the cs tag, repairing it if any *DI or DI* op sequences
            // are found for a large indel
            let cs_bytes = cs.as_bytes();
            match self.parse_cs_tag(aln, cs_bytes, max_cs_ops) {
                Ok(_) => {},
                Err(_) => {
                    let cs_bytes = self.repair_cs_tag(cs_bytes);
                    self.parse_cs_tag(aln, &cs_bytes, max_cs_ops).expect(
                        "Unexpected failure on second call to parse_cs_tag."
                    );
                }
            };

            // check for something to split
            if self.n_large_indels == 0 { continue }

            // finish the read encoding when large indels are present
            self.read_chunks.push(ReadChunk{
                chunk_type: ReadChunkType::RightClip,
                qry_pos0:   self.qry_pos0, // read_len when no right clip
                ref_pos0:   0,
                qry_bases:  if self.qry_pos0 >= self.read_len { Vec::new() } 
                            else { aln.seq[self.qry_pos0..].as_bytes().to_vec()},
                ref_bases:  self.faidx.get_ref_seq(
                     &aln.rname, 
                    self.ref_pos0 + 1, 
                      self.ref_pos0 + 1000, // collect an extra 1kb of reference
                        false
                ),
                cs_ops:     Vec::new(),
                cigar_ops:  Vec::new(),
            });
            self.last_chunk_i0 += 1;

            // suppress any trivial RetainedAsis chunks between/around large indels
            // they are unlikely to represent a true alignment
            self.n_large_indels = self.suppress_trivial_chunks();
            if self.n_large_indels == 0 { continue }

            // work in reverse across the alignment, splitting off trailing retained 
            // alignments distal to large indel chunks
            // CCCCCC RRRRRR [DDDDDD RRRRRR] DDDDDD RRRRRR CCCCCC
            let mut n_committed_splits = 0_usize;
            for dc_i0 in (0..self.read_chunks.len() - 1).rev() {

                // take action on the RetainedAsIs chunks we need to commit as alns
                // which may have been modified by distal LargeIndel chunks
                if self.read_chunks[dc_i0].chunk_type != ReadChunkType::RetainedAsIs { continue }

                // minimap2 indels are left-aligned
                // extend the preceding RetainedAsIs when possible to capture any (micro)homologous bases
                // use the minimap2 extension algorithm to avoid premature breaking at small sequence differences
                // examples with (micro)homology at the ends of a larger SV
                // TODO #1: add an option to suppress microhomology search to retain only the CIGAR span?
                // TODO #2: improve handling when multiple SVs are found in a tandem repeat span?
                //              dddDDDDDDDD
                //  ref --------MMM~~~~~~~~MMM--------   --------MMM~~~~~~~~MMM--------
                //  qry --------           mMM--------   --------mMM--------
                //              iiiIIIIIIII
                //  ref --------           MMM--------   --------MMM--------
                //  qry --------mMM~~~~~~~~MMM--------   --------mMM~~~~~~~~MMM--------
                // examples with changes in the number of larger tandem repeat elements
                // importantly, (micro)homology here can extend past the initial indel
                //              DDDDD
                //  ref --------123451234512345--------  --------123451234512345--------
                //  qry --------     1234512345--------  --------1234512345--------
                //              IIIII
                //  ref --------     1234512345--------  --------1234512345--------
                //  qry --------123451234512345--------  --------123451234512345--------
                let pc = &self.read_chunks[dc_i0 - PC_OFFSET]; // pc = proximal chunk, id = large indel, dc = distal chunk
                let id = &self.read_chunks[dc_i0 - ID_OFFSET];
                let n_pc_cg_ops  = pc.cigar_ops.len();
                let n_pc_cs_ops  = pc.cs_ops.len();
                let mut qry = id.qry_bases.to_vec();
                let mut tgt = id.ref_bases.to_vec();
                for chunk in &self.read_chunks[dc_i0..] {
                    qry.extend_from_slice(&chunk.qry_bases);
                    tgt.extend_from_slice(&chunk.ref_bases);
                }
                let (
                    added_match_len, added_identity_len, n_added_qry_bases, 
                    added_cigar_ops, added_cs_ops,
                ) = self.dp_extension(&qry, &tgt);
                // CCCCCC RRRRRR [DDDDDD RRRRRR] DDDDDD RRRRRR CCCCCC
                self.read_chunks[dc_i0 - PC_OFFSET].cigar_ops[n_pc_cg_ops - 1].op_len += added_match_len;
                self.read_chunks[dc_i0 - PC_OFFSET].cigar_ops.extend(added_cigar_ops);
                self.read_chunks[dc_i0 - PC_OFFSET].cs_ops[n_pc_cs_ops - 1].op_len += added_identity_len;
                self.read_chunks[dc_i0 - PC_OFFSET].cs_ops.extend(added_cs_ops);
                self.read_chunks[dc_i0 - ID_OFFSET].qry_pos0 += n_added_qry_bases;

                // finalize and commit the new trailing alignment
                let mut trailing_tags = tags::SamTags::new(aln.tags.tags.clone());
                let (dc_cs, dc_as, dc_de) = self.get_cs_as_de_tags(&self.read_chunks[dc_i0].cs_ops);
                trailing_tags.set_tag_value("cs:Z:", &dc_cs);
                trailing_tags.set_tag_value("AS:i:", &dc_as);
                trailing_tags.set_tag_value("de:f:", &dc_de);
                trailing_tags.set_tag_value(&self.distal_split_tag, &1);
                let dc_cigar = Self::get_cigar_string(
                    &self.read_chunks[dc_i0].cigar_ops, 
                    self.read_chunks[dc_i0].qry_pos0, 
                    self.read_len - self.read_chunks[dc_i0 + 1].qry_pos0
                );
                let trailing_aln = SamRecord{  
                    qname: aln.qname.clone(),
                    flag:  flag::SamFlag::new(aln.flag.flag | flag::SUPPLEMENTAL), 
                    rname: aln.rname.clone(),
                    pos1:  (self.read_chunks[dc_i0].ref_pos0 + 1) as u32,
                    mapq:  aln.mapq,
                    cigar: cigar::CigarString{cigar: dc_cigar},
                    rnext: aln.rname.clone(),
                    pnext: 0, // TODO: add a value?
                    tlen:  aln.tlen,
                    seq:   aln.seq.clone(), 
                    qual:  qual::SamQual::new(&aln.qual.qual), 
                    tags:  trailing_tags, 
                };
                split_alns.push(trailing_aln);

                // break when all large indels are split
                n_committed_splits += 1;
                if n_committed_splits == self.n_large_indels { break } // the first RetainedAsIs chunk is this modified aln
            }

            // update the first alignment chunk, which is otherwise retained as is
            // CCCCCC RRRRRR [DDDDDD RRRRRR] DDDDDD RRRRRR CCCCCC
            let (aln_cs, aln_as, aln_de) = self.get_cs_as_de_tags(&self.read_chunks[1].cs_ops);
            aln.tags.set_tag_value("cs:Z:", &aln_cs);
            aln.tags.set_tag_value("AS:i:", &aln_as);
            aln.tags.set_tag_value("de:f:", &aln_de);
            aln.cigar.cigar = Self::get_cigar_string(
                &self.read_chunks[1].cigar_ops,
                self.read_chunks[1].qry_pos0,
                self.read_len - self.read_chunks[2].qry_pos0,
            );
        }

        // update SA tags and aggregated alignments as needed; return the results
        // SA tags are aggregated over all output alignments for the read, whether split or not
        if !split_alns.is_empty() {
            alns.extend(split_alns);  
            let mut primary_sa_component: (usize, String) = (0, String::default());
            let mut other_sa_components: Vec<(usize, String)> = Vec::new();
            for (aln_i, aln) in alns.iter().enumerate() {
                let aln_sa_component = aln.get_aln_sa_component();
                if aln.check_flag_all(flag::SUPPLEMENTAL){
                    other_sa_components.push((aln_i, aln_sa_component));
                } else {
                    primary_sa_component = (aln_i, aln_sa_component);
                }
            } 
            for (aln_i, aln) in alns.iter_mut().enumerate() {
                let sa_tag_components: Vec<String> = if aln_i == primary_sa_component.0 {
                    other_sa_components.iter().map(|(_, c)| c.clone()).collect()
                } else {
                    vec![
                        primary_sa_component.1.clone(),
                        other_sa_components.iter().filter_map(|(i, c)| {
                            if aln_i == *i { None } else { Some(c.clone()) }
                        }).collect()
                    ]
                };
                aln.tags.set_tag_value("SA:Z:", &sa_tag_components.join(""));
            } 
        }
        alns
    }

    /* -------------------------------------------------------------------------
       parse cs tags to find large indels and collect data to split them
    ------------------------------------------------------------------------- */
    /// Parse an aln cs tag, throwing an error if a large indel is flanked by 
    /// a * rather than a : opertion to trigger cs tag repair.
    fn parse_cs_tag(
        &mut self,
        aln: &SamRecord,
        cs_bytes: &[u8],
        max_cs_ops: usize,
    ) -> Result<(), Box<dyn Error>> {

        // initialize reference-oriented position trackers
        self.qry_pos0 = aln.get_clip_left() as usize;
        self.ref_pos0 = (aln.pos1 - 1) as usize;
        self.in_large_indel = false;

        // initialize the first, always-present read chunks
        self.read_chunks.clear();
        self.read_chunks.push(ReadChunk{
            chunk_type: ReadChunkType::LeftClip,
            qry_pos0:   0,
            ref_pos0:   0,
            qry_bases:  if self.qry_pos0 == 0 { Vec::new() } 
                        else { aln.seq[..self.qry_pos0].as_bytes().to_vec()},
            ref_bases:  Vec::new(),
            cs_ops:     Vec::new(),
            cigar_ops:  Vec::new(),
        });
        self.read_chunks.push(ReadChunk{
            chunk_type: ReadChunkType::RetainedAsIs,
            qry_pos0:   self.qry_pos0, // 0 when no left clip
            ref_pos0:   self.ref_pos0,
            qry_bases:  Vec::new(),
            ref_bases:  Vec::with_capacity(self.read_len),
            cs_ops:     Vec::with_capacity(max_cs_ops),
            cigar_ops:  Vec::with_capacity(max_cs_ops),
        }); 
        self.last_chunk_i0 = 1;
        self.pending_indel = None;
        self.n_large_indels = 0;

        // scan the minimap2 cs tag to find large indels and collect required metadata
        let mut cs_bytes = cs_bytes.iter();
        self.cs_op = *cs_bytes.next().unwrap();
        self.op_val.clear();
        while let Some(byte) = cs_bytes.next() {
            if byte.is_ascii_alphanumeric() {
                self.op_val.push(*byte);
            } else {
                self.handle_cs_op(&aln, max_cs_ops)?;
                self.cs_op = *byte;
                self.op_val.clear();
            }
        }
        self.handle_cs_op(&aln, max_cs_ops)?; 
        Ok(())
    }

    /// Process one cs:Z:tag operation. 
    fn handle_cs_op(
        &mut self,
        aln: &SamRecord,
        max_cs_ops: usize,
    ) -> Result<(), Box<dyn Error>> {
        match self.cs_op {
            // :[0-9]+   Identical sequence length
            b':' => {
                // handle a pending string of indel ops
                self.handle_pending_indel(max_cs_ops, self.cs_op)?; 
                
                // commit the identity span to the (new) RetainedAsIs
                let op_val = unsafe { from_utf8_unchecked(&self.op_val) };
                let op_len = op_val.parse::<usize>().unwrap();
                let qry_seq = &aln.seq.as_bytes()[self.qry_pos0..self.qry_pos0 + op_len];
                let chunk = &mut self.read_chunks[self.last_chunk_i0];
                chunk.qry_bases.extend(qry_seq);
                chunk.ref_bases.extend(qry_seq); // since identical
                chunk.cs_ops.push(MatchOp{ 
                    op: self.cs_op, 
                    op_len, 
                    op_val: Vec::new(),
                });
                if chunk.cigar_ops.is_empty() || 
                   chunk.cigar_ops[chunk.cigar_ops.len() - 1].op != b'M' {
                    chunk.cigar_ops.push(MatchOp{ 
                        op: b'M', 
                        op_len, 
                        op_val: Vec::new(),
                    });
                } else {
                    let max_i0 = chunk.cigar_ops.len() - 1;
                    chunk.cigar_ops[max_i0].op_len += op_len;
                }
                self.qry_pos0 += op_len;
                self.ref_pos0 += op_len;
            },

            // *[acgtn][acgtn]   Substitution: target to query
            b'*' => {
                //     S
                // rrrrRrrrr
                // qqqqQqqqq
                //     A
                
                // handle a pending string of indel ops
                self.handle_pending_indel(max_cs_ops, self.cs_op)?; 
                
                // commit the mismatch to the (new) RetainedAsIs
                let chunk = &mut self.read_chunks[self.last_chunk_i0];
                chunk.qry_bases.push(self.op_val[1].to_ascii_uppercase()); 
                chunk.ref_bases.push(self.op_val[0].to_ascii_uppercase()); 
                chunk.cs_ops.push(MatchOp{ 
                    op: self.cs_op, 
                    op_len: 1, 
                    op_val: self.op_val.clone(),
                });
                if chunk.cigar_ops.is_empty() || 
                   chunk.cigar_ops[chunk.cigar_ops.len() - 1].op != b'M' {
                    chunk.cigar_ops.push(MatchOp{ 
                        op: b'M', 
                        op_len: 1, 
                        op_val: Vec::new(),
                    });
                } else {
                    let max_i0 = chunk.cigar_ops.len() - 1;
                    chunk.cigar_ops[max_i0].op_len += 1;
                }
                self.qry_pos0 += 1;
                self.ref_pos0 += 1;
            },

            // +[acgtn]+   Insertion to the target
            b'+' => {
                //    *INI     insertions may have heteroduplex bases within homoduplex query run
                // rrrr   Rrrr
                // qqqqQqqqqqq
                //    aA Aa
                let op_len = self.op_val.len();
                if self.pending_indel.is_none() {
                    self.pending_indel = Some(ReadChunk{
                        chunk_type: ReadChunkType::LargeIndel,
                        qry_pos0:   self.qry_pos0,
                        ref_pos0:   self.ref_pos0,
                        qry_bases:  Vec::with_capacity(op_len * 2),
                        ref_bases:  Vec::new(), // simple insertions will never need an allocation
                        cs_ops:     Vec::with_capacity(max_cs_ops),
                        cigar_ops:  Vec::with_capacity(max_cs_ops),
                    });
                }
                let pending_indel = self.pending_indel.as_mut().unwrap();
                pending_indel.qry_bases.extend(self.op_val.iter().map(|b| b.to_ascii_uppercase()));
                pending_indel.cs_ops.push(MatchOp{ 
                    op: self.cs_op, 
                    op_len: op_len, 
                    op_val: self.op_val.clone(),
                });
                pending_indel.cigar_ops.push(MatchOp{ 
                    op: b'I',  
                    op_len: op_len,
                    op_val: Vec::new(),
                });
                self.qry_pos0 += op_len;
                self.in_large_indel |= op_len >= self.min_sv_len;
            },

            // -[acgtn]+   Deletion from the target
            b'-' => {
                //     DDD
                // rrrrRrrrrrr
                // qqqq   Qqqq
                //   aA   Aa
                let op_len = self.op_val.len();
                if self.pending_indel.is_none() {
                    self.pending_indel = Some(ReadChunk{
                        chunk_type: ReadChunkType::LargeIndel,
                        qry_pos0:   self.qry_pos0,
                        ref_pos0:   self.ref_pos0,
                        qry_bases:  Vec::new(), // simple deletions will never need an allocation
                        ref_bases:  Vec::with_capacity(op_len * 2),
                        cs_ops:     Vec::with_capacity(max_cs_ops),
                        cigar_ops:  Vec::with_capacity(max_cs_ops),
                    });
                }
                let pending_indel = self.pending_indel.as_mut().unwrap();
                pending_indel.ref_bases.extend(self.op_val.iter().map(|b| b.to_ascii_uppercase()));
                pending_indel.cs_ops.push(MatchOp{ 
                    op: self.cs_op, 
                    op_len: op_len, 
                    op_val: self.op_val.clone(),
                });
                pending_indel.cigar_ops.push(MatchOp{ 
                    op: b'D', 
                    op_len: op_len, 
                    op_val: Vec::new(),
                });
                self.ref_pos0 += op_len;
                self.in_large_indel |= op_len >= self.min_sv_len;
            },
            _   => panic!("Unsupported cs op {}.", self.cs_op),
        }
        Ok(())
    }

    /// Handle a pending string of indel ops I, D, DI, ID, etc. on a match op.
    /// Any D or I op could be big or small, e.g., small-I:large-D, etc.    
    fn handle_pending_indel(
        &mut self,
        max_cs_ops: usize,
        calling_op: u8,
    ) -> Result<(), Box<dyn Error>> {
        let Some(indel) = &mut self.pending_indel else { return Ok(()) };

        // commit two new chunks when any D or I op was >= min_sv_len
        if self.in_large_indel {

            // enforce flanking op : integrity here 
            let chunk = &mut self.read_chunks[self.last_chunk_i0];
            if chunk.cs_ops[chunk.cs_ops.len() - 1].op == b'*' ||
               calling_op == b'*' { 
                return Err("Large indels must be flanked by : operations.".into()); 
            } 

            // commit the large indel and initialize the next retained chunk
            self.read_chunks.push(self.pending_indel.take().unwrap()); 
            self.read_chunks.push(ReadChunk{
                chunk_type: ReadChunkType::RetainedAsIs,
                qry_pos0:   self.qry_pos0,
                ref_pos0:   self.ref_pos0,
                qry_bases:  Vec::new(),
                ref_bases:  Vec::with_capacity(self.read_len),
                cs_ops:     Vec::with_capacity(max_cs_ops),
                cigar_ops:  Vec::with_capacity(max_cs_ops),
            }); 
            self.last_chunk_i0 += 2;
            self.n_large_indels += 1;
            self.in_large_indel = false;

        // append exclusively short indels to the preceding/current RetainedAsIs chunk
        // don't need to enforce flanking op : integrity here
        } else {
            let chunk = &mut self.read_chunks[self.last_chunk_i0];
            chunk.qry_bases.extend(&indel.qry_bases);
            chunk.ref_bases.extend(&indel.ref_bases);
            chunk.cs_ops.extend_from_slice(&indel.cs_ops);
            chunk.cigar_ops.extend_from_slice(&indel.cigar_ops);
            self.pending_indel = None;
        }
        Ok(())
    }

    /* -------------------------------------------------------------------------
       make adjustments to alignment encodings
    ------------------------------------------------------------------------- */
    /// Repair a cs tag with a large indel that has * operations adjacent to the
    /// large indel. All large indels must be flanked by : operations so that
    /// committed chunk alns always start and end with : operations. To achieve
    /// this, * operations in a run of *+- operations are converted to a -+ pair.
    fn repair_cs_tag(&mut self, cs: &[u8]) -> Vec<u8> {

        // collect ops with information required to establish op runs
        let mut cs_bytes = cs.iter();
        self.cs_op = *cs_bytes.next().unwrap();
        self.op_val.clear();
        let mut ops: Vec<(bool, u8, Vec<u8>)> = Vec::new();
        while let Some(byte) = cs_bytes.next() {
            if byte.is_ascii_alphanumeric() {
                self.op_val.push(*byte);
            } else {
                ops.push((
                    self.cs_op == b':', 
                    self.cs_op, 
                    self.op_val.to_vec()
                ));
                self.cs_op = *byte;
                self.op_val.clear();
            }
        }
        ops.push((
            self.cs_op == b':', 
            self.cs_op, 
            self.op_val.to_vec()
        ));

        // finds runs of non-identity ops and convert any * ops within them to -+
        let mut cs_out: Vec<u8> = Vec::new();
        for op_chunk in ops.chunk_by(|a, b| a.0 == b.0){

            // commit identity ops as is
            if op_chunk[0].0 {
                for op in op_chunk {
                    cs_out.push(op.1);
                    cs_out.extend(&op.2);
                }
            
            // convert * ops in non-identity runs with indels to -+
            } else {
                let chunk_has_indel = op_chunk.iter().any(|op| op.1 != b'*');
                for op in op_chunk {
                    if chunk_has_indel && op.1 == b'*' {
                        cs_out.push(b'-');
                        cs_out.push(op.2[0]); // delete the ref base
                        cs_out.push(b'+');
                        cs_out.push(op.2[1]); // insert the alt base

                    // commit isolated * ops and +- ops as is
                    } else {
                        cs_out.push(op.1);
                        cs_out.extend(&op.2);
                    }
                }
            }
        }
        cs_out
    }

    /// Suppress any trivial RetainedAsIs chunks between two large indels, e.g. 2M,
    /// by merging them into a single large indel. Must be >=2 large indels.
    fn suppress_trivial_chunks(&mut self) -> usize {
        // CCCCCC RRRRRR [DDDDDD RRRRRR] DDDDDD RRRRRR CCCCCC
        for rc_i0 in (1..self.read_chunks.len()).rev() {
            if self.read_chunks[rc_i0].chunk_type != ReadChunkType::RetainedAsIs { continue }
            let asc = self.get_aln_score(&self.read_chunks[rc_i0].cs_ops);
            if asc < self.min_chunk_score {
                let id_i0 = rc_i0 - 1;
                for c_i0 in rc_i0..=rc_i0 + 1 { 
                    let chunk = self.read_chunks[c_i0].clone();
                    self.read_chunks[id_i0].qry_bases.extend(chunk.qry_bases);
                    self.read_chunks[id_i0].ref_bases.extend(chunk.ref_bases);
                    // NB: cs_ops and cigar_ops for indel chunks are never read downstream of suppress_trivial_chunks
                }
                self.read_chunks.remove(rc_i0 + 1);
                self.read_chunks.remove(rc_i0);
                self.n_large_indels -= 1;
            }
        }
        self.read_chunks.len().saturating_sub(2) / 2
    }

    /// Re-implementation of `rammap::dp_extension` with support for adjustable zdrop
    /// and customized return suitable for extending an upstream RetainedAsIs chunk.
    /// 
    /// Aligns from position 0 outward, stopping at the best score. Returns the 
    /// optimal-scoring prefix alignment (may not reach the end of either sequence).
    /// 
    /// Extension of the left anchor alignment flanking a large indel is essential
    /// to match the alignments that minimap2 would have generated if it had not
    /// originally placed the gap into the CIGAR string. 
    fn dp_extension(
        &self, 
        qry: &[u8], 
        tgt: &[u8], 
    ) -> (usize, usize, usize, Vec<MatchOp>, Vec<MatchOp>) {
        use rammap::align::dp::{self, EXTENSION_ONLY};
        use rammap::align::extend::build_scoring_matrix;
        
        // building extension scoring, ensuring that z-drop will hit before any split SV is spanned
        let mat = build_scoring_matrix(self.dp_scoring.match_score, self.dp_scoring.mismatch);
        let z_drop = (self.dp_scoring.gap_extend * self.min_sv_len as i32 / 2).min(200); 
        let bandwidth = (self.min_sv_len as i32).min(50);

        // run the extension alignment
        let mut ez = dp::DpResult::default();
        dp::extend_single_affine(
            &encode_nt4(&qry), &encode_nt4(&tgt), 
            5, &mat,
            self.dp_scoring.gap_open as i8,  self.dp_scoring.gap_extend as i8,
            bandwidth, z_drop, 0, EXTENSION_ONLY, &mut ez,
        );

        // short-circut when no productive extension (micro)homology
        if ez.max <= 0 || ez.cigar.is_empty() || ez.zdropped == 0 {
            return (0, 0, 0, Vec::new(), Vec::new()) 
        }
        if (ez.cigar[ez.cigar.len() - 1] & 0xf) != 0 {
            ez.cigar.truncate(ez.cigar.len() - 1); // remove trailing I or D op
        }
        if ez.cigar.is_empty() {
            return (0, 0, 0, Vec::new(), Vec::new()) 
        }

        // handle a first M op, which is appended by caller to the left anchor alignment
        let mut added_match_len = 0;
        let mut added_identity_len = 0;
        let mut n_added_qry_bases = 0;
        let mut qry_i0 = 0;
        let mut tgt_i0 = 0;
        let mut cigar_op: Option<MatchOp> = None;
        let mut added_cigar_ops = Vec::new();
        let mut cs_op: Option<MatchOp> = None;
        let mut added_cs_ops = Vec::new();
        let mut min_cigar_i0 = 0;
        if (ez.cigar[0] & 0xf) == 0 {  
            // determine how much the anchor identity was extended by homology match bases
            // remembering that CIGAR M op may span over a base mismatch
            // MMM  (3) added_match_len
            // :*:  (1) added_identity_len
            // 012
            added_match_len = (ez.cigar[0] >> 4) as usize;
            while added_identity_len < added_match_len && qry[added_identity_len] == tgt[added_identity_len]{
                added_identity_len += 1;
            }
            n_added_qry_bases = added_match_len; 
            qry_i0 = added_identity_len; 
            tgt_i0 = added_identity_len; 

            // finish converting the first CIGAR match op to cs if it contained mismatched bases
            if added_identity_len < added_match_len {
                Self::add_extension_match_bases(
                    added_match_len - added_identity_len,
                    qry, 
                    tgt, 
                    &mut qry_i0, 
                    &mut tgt_i0, 
                    &mut cs_op, 
                    &mut added_cs_ops, 
                ); 
            }
            min_cigar_i0 += 1;             
        }

        // add any additional homology ops reprenting an imperfect but extended alignment
        if ez.cigar.len() > min_cigar_i0 {
            for c in &ez.cigar[min_cigar_i0..] {
                let op_len = (c >> 4) as usize;
                match c & 0xf {
                    0 => {  // M
                        Self::add_extension_match_bases(
                            op_len,
                            qry, 
                            tgt, 
                            &mut qry_i0, 
                            &mut tgt_i0, 
                            &mut cs_op, 
                            &mut added_cs_ops, 
                        ); 

                        if cigar_op.is_some() { added_cigar_ops.push(cigar_op.as_ref().unwrap().clone()) }
                        cigar_op = Some(MatchOp { 
                            op: b'M', 
                            op_len, 
                            op_val: Vec::new()
                        });
                        n_added_qry_bases += op_len;
                    }
                    1 => {  // I
                        if cs_op.is_some() { added_cs_ops.push(cs_op.as_ref().unwrap().clone()) }
                        cs_op = Some(MatchOp { 
                            op: b'+', 
                            op_len, 
                            op_val: qry[qry_i0..qry_i0 + op_len].to_vec()
                        });
                        qry_i0 += op_len; 

                        if cigar_op.is_some() { added_cigar_ops.push(cigar_op.as_ref().unwrap().clone()) }
                        cigar_op = Some(MatchOp { 
                            op: b'I', 
                            op_len, 
                            op_val: Vec::new()
                        });
                        n_added_qry_bases += op_len;
                    }             
                    2 => {  // D 
                        if cs_op.is_some() { added_cs_ops.push(cs_op.as_ref().unwrap().clone()) }
                        cs_op = Some(MatchOp { 
                            op: b'-', 
                            op_len, 
                            op_val: tgt[tgt_i0..tgt_i0 + op_len].to_vec()
                        });
                        tgt_i0 += op_len;
                        
                        if cigar_op.is_some() { added_cigar_ops.push(cigar_op.as_ref().unwrap().clone()) }
                        cigar_op = Some(MatchOp { 
                            op: b'D', 
                            op_len, 
                            op_val: Vec::new()
                        });
                    }             
                    _ => { }
                }
            }
        };

        // finish up and send the results
        if cs_op.is_some() { added_cs_ops.push(cs_op.unwrap()) }
        if cigar_op.is_some() { added_cigar_ops.push(cigar_op.unwrap()) }
        (
            added_match_len, added_identity_len, n_added_qry_bases, 
            added_cigar_ops, added_cs_ops
        )
    }
    /// Handle conversion of one CIGAR M operation to cs encoding.
    fn add_extension_match_bases(
        n_bases: usize,
        qry: &[u8], 
        tgt: &[u8], 
        qry_i0: &mut usize,
        tgt_i0: &mut usize,
        cs_op:  &mut Option<MatchOp>,
        added_cs_ops: &mut Vec<MatchOp>,
    ){
        for _ in 0..n_bases {

            // begin or grow a cs identity operation (:)
            if qry[*qry_i0] == tgt[*tgt_i0] {
                if cs_op.is_none() || cs_op.as_ref().unwrap().op != b':' { 
                    if cs_op.is_some() { added_cs_ops.push(cs_op.as_ref().unwrap().clone()) }
                    *cs_op = Some(MatchOp { 
                        op: b':', 
                        op_len: 0, 
                        op_val: Vec::new()
                    });
                }
                cs_op.as_mut().unwrap().op_len += 1;

            // commit a single-base mismatch cs operation (*)
            } else {
                if cs_op.is_some() { added_cs_ops.push(cs_op.as_ref().unwrap().clone()) }
                *cs_op = Some(MatchOp { 
                    op: b'*', 
                    op_len: 1, 
                    op_val: vec![tgt[*tgt_i0], qry[*qry_i0]]
                });
            }
            *qry_i0 += 1; 
            *tgt_i0 += 1;
        }
    }

    /* -------------------------------------------------------------------------
       parse match ops on RetainedAsIs chunks into output strings and scores
    ------------------------------------------------------------------------- */
    /// Collapse `&[MatchOp]` to a CIGAR string. Clips must be soft clips.
    fn get_cigar_string(
        cigar_ops:  &[MatchOp], 
        left_clip:  usize, 
        right_clip: usize,
    ) -> String {
        let mut cigar = if left_clip > 0 { 
            format!("{left_clip}S") 
        } else { 
            "".to_string() 
        };
        for op in cigar_ops {
            cigar.push_str(&format!("{}{}", op.op_len, op.op as char));
        }
        if right_clip > 0 { 
            cigar.push_str(&format!("{right_clip}S"));
        };
        cigar
    }
    /// Collapse `&[MatchOp]` to `cs:Z:`, `AS:i:`, and `de:f:` tag values.
    fn get_cs_as_de_tags(&self, cs_ops: &[MatchOp]) -> (String, i32, f64) {
        let mut cs  = "".to_string();
        let mut asc = 0;
        let mut n_de_mismatches = 0_f64;
        let mut n_de_matches = 0_f64;
        unsafe{
            for op in cs_ops {
                match op.op {
                    b':' => {
                        cs.push_str(&format!("{}{}", op.op as char, op.op_len));
                        asc += self.dp_scoring.match_score * op.op_len as i32;
                        n_de_matches += op.op_len as f64;
                    },
                    b'*' => {
                        cs.push_str(&format!("{}{}", op.op as char, from_utf8_unchecked(&op.op_val)));
                        asc -= self.dp_scoring.mismatch;
                        n_de_mismatches += 1.0;
                    },
                    b'+' => {
                        cs.push_str(&format!("{}{}", op.op as char, from_utf8_unchecked(&op.op_val)));
                        let asc1 = self.dp_scoring.gap_open  + self.dp_scoring.gap_extend  * op.op_len as i32;
                        let asc2 = self.dp_scoring.gap_open2 + self.dp_scoring.gap_extend2 * op.op_len as i32;
                        asc -= asc1.min(asc2);
                        n_de_mismatches += 1.0;
                    },
                    b'-' => {
                        cs.push_str(&format!("{}{}", op.op as char, from_utf8_unchecked(&op.op_val)));
                        let asc1 = self.dp_scoring.gap_open  + self.dp_scoring.gap_extend  * op.op_len as i32;
                        let asc2 = self.dp_scoring.gap_open2 + self.dp_scoring.gap_extend2 * op.op_len as i32;
                        asc -= asc1.min(asc2);
                        n_de_mismatches += 1.0;
                    },
                    _   => panic!("Unsupported cs op {}.", op.op as char),
                }
            }
        }
        let de = n_de_mismatches / (n_de_mismatches + n_de_matches);
        (cs, asc, de)
    }
    /// Get just the alignment score for a RetainedAsIs cs_ops.
    fn get_aln_score(&self, cs_ops: &[MatchOp]) -> i32 {
        let mut asc = 0;
        for op in cs_ops {
            match op.op {
                b':' => {
                    asc += self.dp_scoring.match_score * op.op_len as i32;
                },
                b'*' => {
                    asc -= self.dp_scoring.mismatch;
                },
                b'+' => {
                    let asc1 = self.dp_scoring.gap_open  + self.dp_scoring.gap_extend  * op.op_len as i32;
                    let asc2 = self.dp_scoring.gap_open2 + self.dp_scoring.gap_extend2 * op.op_len as i32;
                    asc -= asc1.min(asc2);
                },
                b'-' => {
                    let asc1 = self.dp_scoring.gap_open  + self.dp_scoring.gap_extend  * op.op_len as i32;
                    let asc2 = self.dp_scoring.gap_open2 + self.dp_scoring.gap_extend2 * op.op_len as i32;
                    asc -= asc1.min(asc2);
                },
                _   => panic!("Unsupported cs op {}.", op.op as char),
            }
        }
        asc
    }
}
