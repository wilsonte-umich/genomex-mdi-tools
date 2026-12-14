//! Support for retrieving sequences via a genome fasta index; a simple wrapper
//! around rust_htslib::faidx.

/// A simple wrapper around `rust_htslib::faidx::Reader`.
pub struct Faidx {
    reader: rust_htslib::faidx::Reader
}
impl Faidx {
    /// Instantiate a new genome fasta reader. `genome_fasta` must already
    /// be indexed to `<genome_fasta>.fai`.
    pub fn new(genome_fasta: &str) -> Self {
        Faidx {
            reader: rust_htslib::faidx::Reader::from_path(genome_fasta).expect(
                &format!("Failed reading genome fasta: {}", genome_fasta)
            )
        }
    }
    
    /// Fetch a reference sequence given chrom, 1-based start, and 1-based end,
    /// inclusive. Optionally, reverse complement the result. All sequences are
    /// returned as uppercase ACGTN.
    pub fn get_ref_seq(
        &self, 
        chrom:  &str, 
        start1: usize, 
        end1:   usize,
        rc:     bool,
    ) -> Vec<u8> {
        let seq = self.reader.fetch_seq(
            chrom, start1 - 1, end1 - 1
        ).expect(
            &format!("Failed reading sequence from genome fasta")
        );
        let mut seq = seq.to_ascii_uppercase();
        if rc { 
            seq = seq.iter().rev().map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _    => b'N',
            }).collect(); 
        }
        seq
    }
}
