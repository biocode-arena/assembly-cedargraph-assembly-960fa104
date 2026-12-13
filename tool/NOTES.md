# CedarGraph Assembly

## Algorithm

CedarGraph Assembly is a CPU-only DNA assembler. For Illumina it builds a
canonical k-mer graph at k=31. K-mers are stored in an open-addressed compact
two-bit hash table with saturated support counts; observations below support
two are excluded. Reverse complements are collapsed. Maximal unitigs are
traversed, and a branch is followed only when its best-supported edge is at
least twice the next edge (a simple sequencing-error bubble rule). Output
unitigs are also checked for support uniformity before they are retained.

For HiFi, k=15 minimizers and for ONT, k=13 minimizers are used to vote for
read-pair coordinate offsets. Candidate suffix-prefix overlaps are checked by
base identity (0.965 for HiFi and 0.82 for ONT), with reverse-strand edges
added explicitly. Mutual one-edge paths are concatenated into contigs. There
is no GPU stage and no separate polishing pass.

## Workflow

`run.sh <manifest.tsv> <out.fa> <threads>` invokes the compiled
`assembler.cpp` program. It reads the manifest's listed FASTQ or FASTQ.GZ
files. Illumina records are streamed through the canonical k-mer counting,
graph traversal and support filter, then FASTA unitigs of at least 500 bp are
written. Long-read records are hash-sampled to a bounded overlap index, then
the minimizer voting, overlap check and path concatenation write FASTA
contigs. `build.sh` compiles `assembler.cpp` into the copied tool directory.
The requested threads value is accepted; the current implementation is
single-process and does not claim parallel speedup.

## References

No external source code or assembly software was used. The implementation is
an original compact de Bruijn unitig traversal and minimizer-voted overlap
path builder based on the standard definitions of those graph types. No
external research papers were consulted during this development run.

## Development results

Exact final development commands were `assemble/build.sh` and
`/usr/bin/time -f 'TIME %e RAM %M' assemble/run.sh ../dev/mini/manifest.tsv
mini-finaltest.fa 8`. On the supplied mini data this measured 82.30 seconds
and 1,780,448 KiB peak RSS. It wrote 9,837 contigs, 7,926,585 assembled
bases, N50 787 bp, and a largest contig of 14,144 bp (statistics measured by
a local FASTA summary). MetaQUAST is absent from this sandbox, so official
genome fraction, misassembly, mismatch, duplication, corrected contiguity,
and read-mapping results were not measured.

## Limits

The Illumina implementation is currently single-process, does not use paired
links or strain phasing, and can lose low-coverage k-mers at the support
cutoff. It caps consumed Illumina records at 20 million and long-read records
at 160,000 to bound memory and runtime; long-read sampling can reduce genome
fraction on very large communities. Long-read contigs are not consensus
polished, so ONT accuracy and repeat resolution are limited. Memory still
grows with the number of distinct k-mers and the overlap index.
