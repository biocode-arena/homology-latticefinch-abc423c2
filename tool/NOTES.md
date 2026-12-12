# LatticeFinch 0.1.0

LatticeFinch searches protein FASTA files on the CPU. It uses fast local alignments to find candidates and combines evidence from related sequences in the input collection. The collection matters. The same pair can score differently in a different search.

## Algorithm

### Choosing a search strategy

The default reader takes blocks of about 16 million sequence-line bytes, keeping whole records. When the database fits in one block, the two inputs together have fewer than 50,000 records and their combined length is at most 8 million residues, the tool makes a graph of all unique sequences. This lets a small domain collection act as its own source of intermediate homologs. Identical sequences share a vertex but retain their separate target identifiers.

For larger inputs, the tool first streams targets against a query index. It keeps direct hits and a limited number of promising sequences for a second, more sensitive search. The direct search continues to cover targets outside the graph. Neither branch reads annotations or uses the spelling of an identifier to predict a relationship.

### Seeds and filtering

Both strategies count words, prefix-sum the counts and store positions in contiguous buckets. Very frequent words are omitted. The graph search uses three masks, `1111`, `1100101` and `10100101`. Its reduced alphabet groups RK, DE, ILMV, FY and ST, leaving other standard residues separate. Within this collection each pair needs screening in only one orientation. The streaming search indexes the queries under `11001101` and `10010100011`. It splits ILMV into IV and LM to reduce collisions and suppresses seeds at highly predictable query positions.

For each word match, a 32-residue SIMD screen scores the middle 16 positions plus any positive contribution from either 8-residue flank. Two small shuffle tables on overlapping bits of the XOR of residue codes approximate the off-diagonal BLOSUM62 scores. I fit the codes and tables to the substitution matrix with a weighted squared-error objective and a stochastic search over codes. The scoring adds an identity bonus explicitly. This approximation is only used for filtering.

Promising seeds extend in both directions on the diagonal with BLOSUM62 and an 11-point drop allowance. The tool retains one promising diagonal per pair across masks, then computes a banded Smith–Waterman score. A gap of length k costs 11 + k. With AVX2, 32 byte lanes track adjacent diagonals. A parallel prefix maximum propagates horizontal gaps, including a carry between the two halves of the vector. The score saturates at 127, safely above the acceptance thresholds. A scalar version implements the same screen on builds without AVX2.

The base thresholds for window, extension and gapped screening are 18, 32, 46 in the graph and 27, 40, 62 in the stream. The last two increase with the log of the product of the sequence lengths. The graph keeps up to 768 passing candidates per scanned sequence before probabilistic scoring.

### Alignment evidence

The final pairwise calculation adds weights of alternative gapped local alignments. It uses a band of radius 64 in the graph and 32 in the stream. BLOSUM62 entries S start with weight 2^(0.395 S). Iterative symmetric scaling approximately normalizes their marginals under the background frequencies in `forward.h`. The match continuation factor is 0.945, with gap initiation 0.025 per direction and extension 0.72. The recurrence adds a fresh start at every cell and carries horizontal and vertical gap sums. Powers of two rescale large partial sums. Only one row is needed for the score.

The model reduces the weights of residues that match their local neighborhood unusually well, using up to 30 residues to each side and a background pseudocount. Sliding self-comparisons at lags 1 through 14 further downweight short repeats. In the graph, each aligned pair earns a small coverage bonus of 7/max(40,L) bits from each sequence of length L. This favors alignments covering much of both domains. The log2 sum is adjusted by subtracting 5, log2(mn/30000) and 3 times (|log2(m/n)| − 0.5), where m and n are the two lengths. Streaming uses stronger composition correction, a query-only coverage bonus of 3/max(40,m), and subtracts 1.2 and log2(mn/30000). This allows matches within longer proteins.

### Profiles and paths

For each graph vertex, up to eight neighbors scoring from 36 to below 112 supply position-specific evidence. A forward and backward pass in a narrower band estimates expected residue counts at each position. This excludes pairs with very large likelihood sums from profile estimation. Counts are smoothed with the base substitution odds. The neighbors of either endpoint can adjust the odds in a new alignment of a weak pair scoring from 20 through 35. The new score receives 80% weight with a bounded adjustment. The weak pair being tested cannot supply its own profile counts.

The graph retains up to 600 neighbors per vertex. Shared neighbors reinforce edges according to the weaker of their two supporting scores, with saturation and a penalty for high degree. A query can reach a target through up to five additional edges. Each step takes the lower of the path and edge scores and subtracts 0.75 bit. Links below 30.5 cannot propagate. At most 192 vertices are expanded per step. The output threshold starts at 28 and increases in the tail of long lists.

### Large collections and reporting

Streaming retains direct hits from 32 bits. Targets of length at most 3,000 scoring at least 34 can enter a pool of up to 24,000 records ranked by (best score − 25)/sqrt(80 + length). The graph includes the queries and admits up to 96 additional records per strongest matching query, stopping around 4.3 million residues or 24,000 vertices. If the queries alone are very large, the code skips graph refinement above 6.5 million residues.

The graph can add a target missed in a particular query's direct search. Strongly supported targets get a bounded bonus based on the ratio of total to qualifying records. The bonus ramps up from 39 to 57 direct bits and is capped at 12 bits. Up to 20 highly similar queries of comparable length can also pass along direct hits, with a 3-bit penalty on the weaker score. The tool merges hits by target ID, sorts by decreasing score, breaks ties by target ID and writes at most 4,000 per query. If the entire search is empty, full local alignment on a bounded sample from the start of the database supplies a best-effort single hit.

The fourth column is a heuristic bit score including any profile and graph evidence. The third column is a nominal E-value computed as query length times total database residues times 2^(-bits). It is monotone within a query. Neither the graph adjustments nor the statistical tail have been calibrated as formal significance tests.

## Workflow

1. `build.sh` compiles `main.cpp` and the local headers with C++17, OpenMP and native CPU optimization, producing `latticefinch` beside the script. There are no downloads. `run.sh` builds on first use if the binary is absent.
2. `run.sh <queries.faa> <db.faa> <out.tsv> <threads>` launches the program. `main.cpp` sets the OpenMP team size, selects the search strategy and writes the output. `base.h` reads FASTA, takes the first header token as the ID and handles both letter cases. Nonstandard residues map to X.
3. `index.h` packs sequences and constructs the compact collection's word indexes. `stream.h` implements the larger database scan and retains candidate targets. `simd.h` provides the context and gapped filters.
4. `forward.h` computes local composition weights and alignment sums. `profile.h` estimates position-specific corrections. `graph.h` scores graph edges and paths. `combine.h` merges direct and indirect evidence.
5. The only search output is the requested TSV with no header. Each line contains the query ID, target ID, estimated E-value and bit score, in that order. The program builds all indexes in memory during the run. No GPU code or precomputed database is used.

## References

- Smith and Waterman's [local alignment paper](https://pubmed.ncbi.nlm.nih.gov/7265238/) informed the gapped filter.
- The substitution scores are the standard BLOSUM62 matrix from Henikoff and Henikoff, [Amino acid substitution matrices from protein blocks](https://doi.org/10.1073/pnas.89.22.10915), with a separate X row and column.
- Frith's [alignment probability models](https://academic.oup.com/bioinformatics/article/36/2/408/5536873) and [sums over alternative alignments](https://genome.cshlp.org/content/34/8/1165) motivated the likelihood calculation. The band, score corrections and parameters here are implementation choices.
- The [study of transitive sequence comparison through intermediate sequences](https://pubmed.ncbi.nlm.nih.gov/9789096/) and [Increasing sequence search sensitivity with transitive alignments](https://pubmed.ncbi.nlm.nih.gov/23457449/) informed the use of neighbors.
- I also consulted Yamada and Tomii on [remote homology scoring matrices](https://academic.oup.com/bioinformatics/article/30/3/317/229250). LatticeFinch uses the BLOSUM62-derived weights described above.

## Development results

All data came from `../dev/mini/`. I used its truth table only in development, including for parameter selection and diagnostics. The results below are in-sample. The development CPU reported AMD EPYC 7543 and AVX2. I used eight threads for these timings.

### Clean-copy measurements

Each row is one end-to-end invocation, from FASTA through TSV, including process launch and excluding compilation and scoring. Time came from Python's monotonic performance counter around the timed command. Peak RSS is the KiB value reported by GNU time. Every run passed the supplied scorer with monotone E-values. For expanded query sets, I checked the whole output and scored only the original 200 query IDs, since those are the queries defined for the supplied scorer.

| Queries and mode | Seconds | Peak KiB | TSV rows | Max per query | Family AUC1 | Superfamily | Fold | Sensitivity at 1% FDR | Probe fraction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 200, default | 8.6949 | 226552 | 12861 | 454 | 0.71835 | 0.52679 | 0.36546 | 0.61231 | 0.22 |
| 200, profiles disabled | 8.6457 | 112068 | 9665 | 278 | 0.69182 | 0.50026 | 0.34604 | 0.60787 | 0.20 |
| 200, forced streaming | 1.7278 | 35420 | 2372 | 145 | 0.34977 | 0.22893 | 0.14788 | 0.27049 | 0.02 |
| 6400, forced streaming | 7.6526 | 224516 | 402498 | 466 | 0.60689 | 0.44991 | 0.31483 | 0.56674 | 0.22 |
| 15177, default | 11.4481 | 232792 | 1090670 | 515 | 0.71835 | 0.52693 | 0.36555 | 0.61231 | 0.22 |
| 15177, forced streaming | 12.0673 | 307084 | 1106111 | 516 | 0.71835 | 0.52702 | 0.36558 | 0.61231 | 0.22 |

The default 200-query search ran at 23.00 queries/s. It constructs a graph over the database even for a small query count. Profile refinement gained about 0.027 family AUC1 at roughly twice the peak memory in this test. The small timing difference between these two individual runs is within the observed run-to-run variation. Streaming reduced cost for a small query set but lost sensitivity when few targets had enough direct evidence to enter the graph. The 6,400-query test added the first 6,200 distinct non-query records from the mini database to the supplied queries. All six tests used the same 15,177 targets, including 50 probes.

### Reproduction commands

I ran these commands from `work/`. The scripts below are embedded here to reproduce the checks without shipping testing dependencies in the executable. For the fresh-copy test I moved the development binary out of `search/` before copying. In a new workspace the binary is already absent. The diagnostic variable `LF_BATCH` reduces the sequence-line byte budget to exercise streaming. `LF_NO_PROFILES` disables profile refinement when present. Neither is needed for normal execution.

```sh
mkdir clean
cp -p search/* clean/
cat > validate.py <<'PY'
import math, os, resource, runpy, subprocess, time
from collections import Counter
from pathlib import Path
dev = Path('../dev/mini')
score = runpy.run_path('../score.py')['score_run']
queries = dev/'queries.faa'
db = dev/'db.faa'
ids = {line[1:].split()[0] for line in queries.read_text().splitlines() if line.startswith('>')}
targets = {line[1:].split()[0] for line in db.read_text().splitlines() if line.startswith('>')}
def run(name, q, **options):
    out = Path(name+'.tsv')
    start = time.perf_counter()
    with open(name+'.rss','w') as log:
        subprocess.run(['/usr/bin/time','-f','%M','clean/run.sh',q,db,out,'8'],
                       env={**os.environ,**options},stderr=log,check=True)
    wall = time.perf_counter()-start
    rss = Path(name+'.rss').read_text().strip()
    seen, block, prev = set(), set(), None
    counts = Counter()
    selected = Path(name+'-mini.tsv')
    with out.open() as f, selected.open('w') as subset:
        for line in f:
            a,b,e,s = line.rstrip().split('\t')
            if a != prev:
                assert a not in seen
                seen.add(a)
                prev, last, block = a, math.inf, set()
            assert a in (ids if q==queries else targets) and b in targets and b not in block
            assert math.isfinite(float(s)) and math.isfinite(float(e)) and float(e)>=0
            assert float(s)<=last and len(block)<4000
            block.add(b)
            counts[a]+=1
            last=float(s)
            if a in ids: subset.write(line)
    print(name,round(wall,4),rss,sum(counts.values()),max(counts.values()),flush=True)
    print(score(dev,out if q==queries else selected,dev,wall if q==queries else None),flush=True)
run('final',queries)
run('no-profile',queries,LF_NO_PROFILES='1')
run('blocked',queries,LF_BATCH='180000')
run('all',db)
run('all-blocked',db,LF_BATCH='1000000')
PY
clean/build.sh && python validate.py | tee validation.log
cat > validate-batch.py <<'PY'
from pathlib import Path
exec(Path('validate.py').read_text().split("run('final',queries)")[0])
more = [s for s in db.read_text().split('>')[1:] if s.splitlines()[0] not in ids]
batch = Path('subset6400.faa')
batch.write_text(queries.read_text()+''.join('>'+s for s in more[:6400-len(ids)]))
run('batch6400',batch,LF_BATCH='1000000')
PY
python validate-batch.py
LF_BATCH=180000 clean/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa once.tsv 1
cmp once.tsv blocked.tsv
```

### Development iterations and checks

The first implementation used a single reduced word, ungapped extension and scalar local alignment. Its mini run took 4.528 s with family AUC1 0.42297, sensitivity at 1% FDR 0.21131 and probe fraction 0.36. The first vectorized screen took 0.144 s and lost sensitivity, with family AUC1 0.38181. A later direct search with revised seed groups and probabilistic scoring achieved 0.42684 in 0.315 s. I chose the more expensive graph for the compact search after testing transitive links on the mini database. I also tested single and multiple masks, length and composition adjustments, and limiting profile updates to weak pairs. The final screen merges promising diagonals across seed shapes before running gapped alignment.

Here are the commands for those historical mini runs, executed after building each respective development revision. The superseded implementations and their tuning variables are not included in this release.

```sh
cat > mini.py <<'PY'
from pathlib import Path
import runpy, sys, time, subprocess, resource
dev = Path("../dev/mini")
out = Path(sys.argv[1])
start=time.perf_counter()
subprocess.run(["search/run.sh",dev/"queries.faa",dev/"db.faa",out,"8"],check=True)
wall=time.perf_counter()-start
print(out, wall, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss, sum(1 for x in out.open()))
print(runpy.run_path("../score.py")["score_run"](dev,out,dev,wall))
PY
search/build.sh && python mini.py base.tsv
search/build.sh && python mini.py simd.tsv
search/build.sh && for w in 12 17 22; do WINDOW=$w UNGAP=31 python mini.py new$w.tsv; done
```

I also used the following development checks. The sanitizer executions completed without diagnostics. The one-thread, eight-thread, scalar and two block-size outputs compared byte-for-byte equal in the streaming checks. These checks used only the supplied files. They were run before removing the local development binary, with the last comparisons repeated against the clean-copy output.

```sh
search/build.sh
LF_BATCH=1000000 python mini.py chunks1.tsv
LF_BATCH=180000 python mini.py chunks2.tsv
cmp chunks1.tsv chunks2.tsv
g++ -std=c++17 -march=native -O1 -g -fno-omit-frame-pointer -fopenmp -fsanitize=address,undefined search/main.cpp -o checked
./checked ../dev/mini/queries.faa ../dev/mini/queries.faa check-small.tsv 4
LF_BATCH=180000 ./checked ../dev/mini/queries.faa ../dev/mini/db.faa check-stream.tsv 8
g++ -std=c++17 -O3 -march=native -mno-avx2 -ffast-math -fopenmp -Wall -Wextra search/main.cpp -o scalar
LF_BATCH=180000 ./scalar ../dev/mini/queries.faa ../dev/mini/db.faa scalar.tsv 4
cmp scalar.tsv chunks2.tsv
LF_BATCH=180000 search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa thread1.tsv 1
cmp thread1.tsv chunks2.tsv
cmp blocked.tsv scalar.tsv
cmp blocked.tsv chunks1.tsv
```

## Limits

- The only execution profile is CPU protein search. The code targets Linux with g++ and OpenMP. Compilation selects instructions for the local CPU, so rebuild on the machine that will execute the search. Packed offsets are 32-bit and the program assumes ordinary protein lengths and a query collection fitting comfortably in memory.
- The supplied mini set contains real domains and probes but no labeled reversed decoys. I did not measure decoy rejection, sensitivity or runtime on either multi-million-target database because those inputs are hidden. I did not measure competing tools because the task excludes running them. There was no GPU, so GPU performance and utilization were not measured.
- Word filtering, band limits and bounded neighbor lists can miss remote homologs, long insertions, short proteins and low-complexity regions. Proteins with several domains or common repeats can create misleading indirect links. The graph and profile scores depend on the other sequences in the same invocation. Splitting a query collection can change the results.
- The time and memory of the graph stage depend on the density of passing pairs. Streaming bounds the number of target sequences retained between blocks, but abundant matches can still make a block expensive. The forced streaming tests check that code path at miniature scale. They do not establish compliance with the full-scale time caps.
- A reported hit, especially a weak or indirect one, is a ranked hypothesis. The E-values are approximations. They can underflow to zero for strong matches.
