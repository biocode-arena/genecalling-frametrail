# FrameTrail 0.1.0

A self-training gene finder for bacterial, archaeal and phage DNA. One C++17
source file (`src/frametrail.cpp`), standard library only, CPU only (no GPU
code). Every model is learned from the input file itself; no sequence, codon
table or gene model of any genome is embedded. No other gene finder is
called, linked or copied.

    genecaller/build.sh                      # g++ -O3 -> genecaller/frametrail
    genecaller/run.sh genome.fna out.gff3 8  # builds first if the binary is missing

Speed on this machine (8 threads): 6.6 Mb single contig 0.6 s, 130 MB RAM;
10 Mb of 300-1500 nt contigs 0.8 s.

## Algorithm

1. **Input.** Contigs are read, encoded (A,C,G,T, anything else = N) on
   both strands, and the hexamer ending at every base is precomputed.
2. **Coding model.** A 3-periodic 5th-order Markov chain (one table per
   codon position, `P(base | 5 previous bases)`) against a 5th-order
   background chain trained on both strands of all the sequence. Every order
   k is interpolated with order k-1,
   `P_k = (n(ctx,b) + A*P_{k-1}) / (n(ctx) + A)`, A = 200, so a 40 kb phage
   falls back to low orders and a 5 Mb genome uses the full hexamer
   statistics. A gene's coding score is the sum of per-codon log-odds;
   prefix sums per frame make every (start, stop) pair O(1).
3. **Self-training.** Bootstrap from the longest ORFs: minimum length about
   4.6/p_stop codons (p_stop from the base composition, clamped to 60..300,
   relaxed if too little sequence qualifies), picked greedily longest-first
   without overlap. Then 4 rounds of predict -> re-estimate (coding tables,
   start-codon usage, RBS motif).
4. **Start model.** (a) Log-odds of ATG/GTG/TTG among predicted starts
   against all candidate starts of the same ORFs. (b) A ribosome-binding-site
   motif: a 6-column weight matrix with a spacer distribution (3..14 nt),
   trained by EM as a "zero or one occurrence per sequence" mixture seeded
   with AGGAGG; a candidate scores
   `log(1 - pi + pi * sum_spacer q(spacer) * exp(PWM log-odds))`, which
   tends to 0 in genomes without a motif. (c) A mild preference for the
   longer alternative of an ORF (0.03 per nt, at most 1.5, and never above
   the best plain score of that ORF, so it changes starts, not gene calls).
5. **Gene selection.** Every (start, stop) pair whose weight
   `coding + start - T` is positive is a node (at most 150 per ORF). A
   dynamic program picks the best-scoring chain along the contig, both
   strands together. Neighbours may overlap (same strand <= 60 nt, convergent
   <= 150, divergent <= 45) at 0.1 per base; a same-strand neighbour closer
   than 60 nt earns up to 2 (operon bonus). T is the per-gene prior: 6;
   3 for inputs below 300 kb (phages); 3 for genes that run in from a contig
   edge (they need no start codon).
6. **Contig ends.** An ORF open at the 5' contig end gets an "edge" start at
   the first whole codon of its frame, so the row length is a multiple of 3.
   An ORF with no stop before the 3' contig end takes part in the dynamic
   program (it blocks false overlapping genes) but is not written, because a
   row without a stop is not counted. Minimum gene length 90 nt.
7. **Genetic code.** The stop set is not assumed. In single-genome mode the
   whole pipeline runs under three hypotheses in parallel threads:
   {TAA,TAG,TGA} (code 11), {TAA,TAG} (TGA is sense: codes 4 and 25) and
   {TAA,TGA} (TAG is sense, recoded phages). Two statistics decide:
   (a) the total chain score of each hypothesis; (b) a read-through test on
   the standard-code genes: for each stop type, the share of genes whose
   next 15..60 in-frame codons behind the stop still score as coding. A
   real stop is followed by coding sequence in frame for 5-20 % of genes, a
   reassigned codon for 75-100 %. A reassignment is accepted when the
   read-through share is >= 0.5 (>= 3 genes, and 0.25 above the TAA share)
   and its total score is higher than the standard one, or when its total
   beats the standard one by 5 % + 10. The stop set used is written in the
   second line of the GFF3 (`stop_set=0|1|2`).
8. **Mixed and short contigs.** When the input has >= 50 contigs, >= 1.5 Mb
   and a length-weighted contig-GC standard deviation >= 3 % (4.5 % if the
   mean contig is below 3 kb), contigs are sorted by GC and cut into
   K = total/0.6 Mb (2..12) bins of equal size, and each bin self-trains its
   own model as in 3. Then two rounds of hard EM: every contig is assigned
   to the model that gives it the highest chain score among the three
   clusters nearest in GC, and each model is retrained on its members. The
   genes of a contig come from its best model. The standard stop set is used
   in this mode, with one guarded exception: after the last round the
   read-through test of step 7 is computed per cluster, and only a cluster
   with >= 20 read-through genes and a share >= 0.5 is re-trained under the
   reassigned stop set and switched if its total score rises. On input of
   standard-code genomes this never triggers.
9. **Threads.** `std::thread` only; contigs are processed in parallel, never
   more threads than the count given to `run.sh`. No GPU is used.
10. **Safety.** If nothing is predicted (tiny or degenerate input) the
    longest stop-terminated ORF is written, so the GFF3 always has a CDS.

## Parameters and how they were set

Only global scalars were tuned, on `dev/mini` and on test sets cut from it
(see below): A = 200; T = 6 / 3 (input < 300 kb) / 3 (edge genes); overlap
limits 60/150/45 and penalty 0.1; operon bonus 2 within 60 nt; upstream
preference 0.03 per nt capped at 1.5; initial start-codon log-odds
(0.7, -0.8, -1.2) used only before the first re-estimation; read-through
thresholds of the genetic-code test. Codon/hexamer tables, start-codon
frequencies and RBS matrices are always re-learned from the input.

## Scores on dev/mini (official scorer, `score.py`)

| item | F1 | precision | recall | start acc. |
|---|---|---|---|---|
| i01 bacterium | 0.985 | 0.986 | 0.983 | 0.940 |
| i02 archaeon | 0.997 | 0.998 | 0.995 | 0.929 |
| i03 code 4 | 0.982 | 0.986 | 0.978 | 0.931 |
| i04 phage 40 kb | 0.933 | 1.000 | 0.875 | 0.980 |
| i05 phage 5 kb | 0.857 | 1.000 | 0.750 | 1.000 |

## Test sets built from the dev items (scripts kept outside the tool)

No other genome was used. From `dev/mini` only:
- 50 kb and 100 kb chunks of i01-i03, each chunk as its own item (small
  genome behaviour, genetic-code call: 57/57 correct);
- the same chunks with Gln codons rewritten to TAG in a share of the genes
  (synthetic TAG reassignment: 39/39 detected, standard chunks 0/39 false);
- i01+i02 cut into 300-1500 nt and 1-30 kb contigs in random orientation
  (F1 0.972 and 0.985); the same with the code 4 item i03 added
  (F1 0.959 and 0.986, the code 4 cluster is found by the guarded check);
- synthetic high-GC versions of i01/i02 (proteins back-translated with
  GC-rich codons, 48-67 % GC) alone and mixed with i01 as contig sets, to
  exercise the bootstrap and the GC-binned mode (F1 0.98-0.99). These are
  only checks of the machinery; no parameter of the tool comes from them
  beyond the scalars listed above.

## Commands run

    cd genecaller && ./build.sh
    ./run.sh ../../dev/mini/i01/genome.fna /tmp/out.gff3 8     # and i02..i05
    python3 eval/ev.py                       # runs the 5 dev items, scores with ../score.py
    python3 eval/ev.py <set dir> -- key=value  # parameter sweeps (T, A, K, overlap, ...)
    python3 eval/frag.py / synth.py / recode.py  # build the test sets above from dev/mini
    cp -r genecaller /tmp/gc_test && rm /tmp/gc_test/frametrail && \
      bash /tmp/gc_test/build.sh && /tmp/gc_test/run.sh dev/mini/i04/genome.fna /tmp/o.gff3 8

`frametrail genome.fna out.gff3 threads [key=value ...]` accepts overrides
for experiments (`T=`, `A=`, `code=0|1|2`, `mode=0|1`, `K=`, `v=1` for a
log on stderr); `run.sh` passes none.

## References (ideas only, no code or parameters taken)

- Hyatt et al. 2010, Prodigal: dynamic programming over start/stop nodes,
  self-training on the input genome, overlap limits.
- Besemer, Lomsadze, Borodovsky 2001, GeneMarkS: iterative self-training,
  3-periodic Markov chains, RBS motif with spacer.
- Delcher et al. 2007, Glimmer3: interpolated Markov models, long-ORF
  bootstrap.
- Bailey & Elkan 1994, MEME: ZOOPS mixture for motif EM.
- Zhu, Lomsadze, Borodovsky 2010, MetaGeneMark: GC-dependent models for
  short fragments (here replaced by GC bins trained on the input itself).
