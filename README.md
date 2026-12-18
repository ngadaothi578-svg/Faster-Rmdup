# Faster-Rmdup(python3)
Clustering UMIs with Hamming distance less than 1.
Make it faster (O(n) time) by using adjacency table and 2-bit encoding.
Now only supprts UMI-tools-directional.

*Support SAM files like: 
(Barcode),(UMI),QNAME     FLAG      RNAME       POS     MAPQ     CIGAR    RNEXT       PNEXT      TLEN(Sequence）    QUAL    NH  HI  AS        nM
*Support multipossessing by CPUs.
*Not support grouping UMIs of varying lengths.
*Not support non-ACGT bases.
