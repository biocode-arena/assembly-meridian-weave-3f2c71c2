# Meridian Weave 0.1.0

## Algorithm

Meridian Weave is an original CPU DNA metagenome assembler for Illumina, HiFi and ONT reads, including manifests that combine these technologies. It does not use a GPU. All manifest rows are coassembled; sample names are labels, not separate assembly jobs. The program uses only input reads during assembly. It contains no reference sequences, reference-derived k-mers or reference-derived anchors.

### Short reads

Overlapping mates are merged using exact 12-base seeds, overlap verification, base qualities and a margin over the next alignment. Disagreements reduce consensus quality. Unmerged mates remain separate reads. A binary cache stores sequences and qualities in the working directory.

The first graph uses closed syncmer anchors with k=21 and s=7 for caches up to 4,000,000,000 bytes, or k=25 and s=11 for larger caches. An anchor is selected when either endpoint s-mer has the minimum canonical s-mer hash within the k-mer. Consecutive anchors define a bidirected sparse de Bruijn edge whose exact intervening sequence is stored in a 128-bit key. The final graph uses k=31, s=11. The code requires adjacent selected anchors to be at most k-s bases apart. N bases and bases below PHRED 10 interrupt edges.

Edge observations are partitioned into 64 files, sorted and counted. The initial small-library graph permits confident single observations; the large-library initial graph requires two observations. The final graph permits a singleton only when its summed base-error probability is at most 0.2. Multiple observations can retain an edge. Graph cleaning removes short tips, weak branching paths, and short bubbles with substantial support imbalance. This favors a representative sequence where alternatives cannot be retained reliably.

Surviving first-pass edges with at least two observations provide trusted correction anchors. Substitutions are changed only when alternate bases produce sufficient trusted k-mer evidence; ambiguous alternatives are left unchanged. The correction index retains only trusted nodes and is freed before building the final graph. Corrected reads and first-pass unitigs seed the final graph. Seed-unitig edges receive two to eight observations according to first-pass support. Corrections replace the existing cache in place, without a second full read cache.

The final graph is compacted into maximal nonbranching unitigs. Unique sampled 21-mers near unitig ends map paired reads. The program estimates each library's insert median and median absolute deviation. Joins require at least two distinct read starts, a reciprocal strongest connection, and a support margin over competing connections. The intervening sequence must be one bounded simple graph path or a verified sequence overlap. Both zero-length and nonempty graph paths must satisfy the estimated insert-size interval. Default execution does not insert unknown sequence to fill a gap. Branch positions are carried through both graph passes. Mapping corrected reads back to assembled sequences identifies junctions with strong contradictory flanks and insufficient spanning support; those junctions are cut.

Graph allocation has a conservative default estimate budget of 48 GiB. If a graph exceeds it, the partition file is reduced by observation support, then mean quality, with deterministic hashing to break a threshold tie. This is a resource safeguard that can reduce low-coverage recovery, not a guarantee that total process memory is below 48 GiB. Disk partitions and the read cache can be large.

### Long reads

Reads are stored in two-bit chunks. Ambiguous bases split reads into A/C/G/T runs; runs shorter than 500 bases are discarded. Canonical exact anchors are sampled by hash at density approximately 1/128: k=23 for HiFi and k=19 if any ONT library is present. Reads shorter than 3 kb use denser sampling. Singleton anchors and anchors occurring more than 180 times are excluded from the initial overlap index.

Shared anchors produce candidate oriented overlaps. Median diagonal filtering, a monotone anchor chain, span/overhang tests, adjacent-base checks, and banded edit checks at overlap boundaries reject weak matches. Typical minimum overlaps are 1,800 bases for HiFi and 1,400 for ONT, reduced for short reads. HiFi also compares anchor conservation against each read's strongest overlap evidence. Contained reads are assigned to strictly longer reads, or a lower ID on an equal-length tie, avoiding containment cycles. Reciprocal best dovetails, ranked by physical overlap, form layouts. Sequence switches occur at an exact anchor near the center of the overlap and close to the median diagonal.

Contained reads and layout reads are placed back onto contigs. A separate dense-anchor index and banded alignment between anchors produce substitution, deletion and insertion votes. Majority-supported consensus changes polish the layout. Up to four HiFi overlap/refinement rounds join compatible polished contigs and remove contained contigs, stopping when no changes remain. HiFi refinement requires at least 0.86 exact-anchor conservation, normalized to the sampling density shared by both sequences; this reduces merging of distinct polished strains. ONT uses two rounds with relaxed refinement thresholds, remaps original reads, polishes again, and repeats two refinement rounds. Single-read contigs retain input errors. This is a representative consensus assembler, not a haplotype phaser.

For mixed short/long libraries, sampled canonical 31-mers identify short contigs already represented by long contigs. Short contigs with at least eight sampled anchors and at least 90% anchor inclusion are removed. Remaining sequences undergo conservative overlap refinement. The inclusion screen does not require every anchor to be collinear; it is intended to reduce redundant output, and can discard closely related alternatives.

## Workflow

Build and run from any current directory:

```sh
assemble/build.sh
assemble/run.sh ../dev/mini/manifest.tsv output.fa 8
```

`build.sh` compiles with `g++ -O3 -DNDEBUG -std=c++17 -fopenmp -pthread`. Only standard C++/POSIX facilities, GCC's parallel sort, OpenMP and Python's standard library are needed. No packages or network access are needed. The submission contains source, not a prebuilt executable. `run.sh` can also build if the executable is missing.

Input is a tab-separated manifest with `sample`, `tech`, and `files` columns. Relative input paths are resolved against the manifest directory. FASTQ, gzip FASTQ, and FASTA parsing are supported. Illumina files one and two are treated as paired R1/R2; additional files are unpaired. Quality characters are interpreted as PHRED+33. FASTA inputs use a default quality where needed.

The stages and actual source files are:

| Stage | Source |
| --- | --- |
| Entry point and offline compilation | `run.sh`, `build.sh` |
| gzip streaming | `stream.py` |
| Manifest parsing, short graph/correction, memory safeguard, FASTA output | `assembler.cpp` |
| Paired overlap merge and binary read cache | `shortprep.hpp` |
| End mapping, insert estimation, supported graph joins | `scaffold.hpp` |
| Read-based junction checking | `validate.hpp` |
| Packed long reads, sparse overlap index, containment and layouts | `longread.hpp` |
| Banded overlap boundary checks | `overlap_check.hpp` |
| Long-read alignment and consensus votes | `polish.hpp` |
| Contig overlap refinement | `refine.hpp` |
| ONT read remapping and second consensus | `repolish.hpp` |
| Removal of redundant short contigs in mixed libraries | `hybrid.hpp` |
| Optional development-only reference checks and simulations | `checks/anchor_check.cpp`, `checks/kmer_check.cpp`, `checks/simulate_short.cpp`, `checks/simulate_long.cpp`, `checks/simulate_strains.py`, `checks/tiny_inputs.py` |
| Insert-size bridge regression | `checks/bridge_bounds.cpp` |
| Name, version, and supported CPU technology combinations | `tool.json` |

Intermediates are written beneath `meridian-work-PID-ATTEMPT` in the caller's current directory and removed after success or a caught error. The program does not use private `/tmp` storage. Output is the requested FASTA, sorted by length, containing sequences at least 500 bases long. Header `cov` is an approximate support annotation, not a calibrated coverage estimate, especially for long and mixed layouts. Logs go to stderr. The requested CPU count bounds OpenMP workers and the process affinity inherited by gzip subprocesses.

## References

No external research papers, assembler source implementations, assembly libraries, or evaluation libraries were consulted or incorporated. The supplied `../TASK.md` and `../score.py` were read to establish the interface and metric definitions. The implementation uses standard graph, hashing, sorting, overlap and alignment concepts. No existing assembler or assembly evaluator was called.

Only the supplied `../dev/mini/` reads and its eight reference files were used for development. Controlled simulations below were generated from those reference files; they are not additional benchmark datasets. Reference checks and simulation outputs are outside `assemble/`. The development helper sources are included for inspection and are never called by `run.sh` or `build.sh`.

## Development results

Measurements were made with eight requested CPU threads and no GPU. The mini library contains 1,323,546 reads (661,773 pairs), totaling 199,855,446 input bases. Its eight reference files contain multiple records, totaling 30,996,159 bases. Timings use `/usr/bin/time -v`; peak RSS is that tool's reported maximum resident set size, not an independently sampled sum of all subprocess memory. Build time is excluded from assembly timings.

The original local anchor checker uses globally unique, hash-sampled canonical 21-mers, collinear chains, bounded gap alignment and end extension. It reports recovery, duplication, edit and contiguity **proxies**. Its anchor breaks are not MetaQUAST misassemblies, and its collinear N50 is not NGA50. It can miss differences in repeats and may split an alignment differently from MetaQUAST. No official assembly accuracy, assembly quality, misassembly count, NGA50, or full-library read-mapping fraction was measured: MetaQUAST and read mapping programs are absent. No comparison against a competing assembler was run because those programs are absent and calling them is prohibited.

### Final measurements

These are single local timings after previous development runs, without confidence intervals or control of filesystem cache state. Every timed assembly starts from its raw reads and includes decompression, correction, graph construction and consensus where applicable. Only mini is the supplied library; all other rows are controlled simulations derived from supplied reference sequence. The short and mixed rows include the final bridge-span correction.

| Input | Wall seconds | Peak RSS (KiB) | Contigs | Bases | N50 (bp) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Supplied mini | 32.79 | 420,284 | 19,070 | 21,909,457 | 1,264 |
| Derived paired 20x | 57.16 | 656,456 | 1,496 | 30,093,175 | 61,112 |
| Derived HiFi 8x | 4.95 | 227,488 | 42 | 31,084,200 | 1,249,665 |
| Derived ONT 12x | 22.17 | 557,224 | 48 | 31,264,420 | 1,579,687 |
| Derived paired + HiFi | 62.43 | 656,728 | 37 | 31,058,448 | 1,538,704 |
| Derived two-strain HiFi | 1.25 | 73,616 | 16 | 8,155,418 | 687,263 |

| Input | Recovery proxy | Duplication proxy | Anchor breaks | Edit bases / 100 kbp proxy | Capped contiguity proxy |
| --- | ---: | ---: | ---: | ---: | ---: |
| Supplied mini | 69.6524% | 1.002103 | 306 | 68.55 | 0.019990 |
| Derived paired 20x | 96.5689% | 1.000182 | 43 | 6.51 | 0.754262 |
| Derived HiFi 8x | 99.5367% | 1.004516 | 1 | 9.33 | 0.996153 |
| Derived ONT 12x | 99.5169% | 1.010784 | 5 | 60.97 | 0.994150 |
| Derived paired + HiFi | 99.6484% | 1.002579 | 1 | 8.66 | 0.996269 |
| Derived two-strain HiFi | 99.8928% | 1.008768 | 1 | 15.77 | 0.997158 |

The capped proxy uses the stated 2 kb minimum block length and 50 kb cap, but its blocks come from the local checker. It is not the official assembly-quality score. The two-strain control is checked against its two derived records (8,091,354 bases), whereas the other rows use all eight supplied reference files.

### Measured development tradeoffs

The first single-k prototype produced 7,469,620 bases with N50 668 in 16.13 seconds and 246,860 KiB reported peak RSS. Merging overlapping mates and using two graph passes substantially increased recovery and contiguity, with additional runtime and memory.

On the controlled 20x paired library, an earlier permissive paired-link selection gave N50 74,660 and 141 local anchor breaks. Requiring a stronger margin over competing paired links reduced these to 37, with N50 63,202. Those are local checker observations, not official misassembly counts. Aggressively cutting every unspanned junction on mini reduced recovery to 47.52% and N50 to 902; the final default instead requires contradictory sequence evidence for a cut.

On an earlier single-genome ONT-derived check, exact reference 21-mer membership improved from 43.58% in raw layouts to 91.41% after the first consensus and 98.47% after refinement/remapping/consensus. Conservation-weighted overlap ranking fragmented the larger ONT-derived library and inflated duplication. Returning to physical-overlap ranking and using relaxed ONT refinement produced 39 contigs, N50 1,579,687 and duplication proxy 1.01027 in the subsequently tested variant. These observations motivated the final ONT pipeline.

The larger-library k=25/count-two correction mode was also forced on the same controlled paired 20x input. It produced 30,119,175 bases, N50 61,629, recovery proxy 96.6553%, and duplication proxy 1.000133 in 43.48 seconds with 400,508 KiB peak RSS. The small-library default produced N50 61,112 in 53.65 seconds with 656,620 KiB. On shallow mini, forcing that mode reduced recovery to 65.9671% and N50 to 1,151, so the small-library default remains k=21. This tests the large-library algorithm branch, not large-community scaling.

A two-strain HiFi control was made from the first supplied Bacillus subtilis reference record plus a version with 40,775 substitutions (mutation probability 1%, seed 29713). The same long-read generator made 4,314 reads / 64,447,545 bases at nominal 8x per strain. Unrestricted polished-contig refinement collapsed sequence and gave 68.5339% recovery. Disabling refinement retained 99.8928% recovery but duplication 1.333803. The final conservation check retained 99.8928% recovery with duplication 1.008768 and N50 687,263. Thresholds 0.86, 0.88 and 0.90 were checked; 0.86 gave the best recovery/duplication tradeoff in these controls. This is a simple derived strain test, not an empirical strain-mixture benchmark.

Forcing the graph estimate budget to 0.05 GiB exercised partition reduction twice. The run completed in 20.30 seconds and produced 1,020 contigs / 769,224 bases with 194,512 KiB peak RSS. This deliberately destructive setting demonstrates the coverage cost of the resource safeguard; it is not the production default and not a measurement of 48 GiB scaling.

### Commands and controlled inputs

All commands below were run from writable `work/`; generated reads, contigs, binaries for checks, logs and JSON checks were kept outside `assemble/`.

```sh
assemble/build.sh
/usr/bin/time -v assemble/run.sh ../dev/mini/manifest.tsv mini-v1.fa 8 > mini-v1.stdout 2> mini-v1.log
g++ -O3 -std=c++17 devcheck2.cpp -o devcheck2
g++ -O3 -std=c++17 kmercheck.cpp -o kmercheck
g++ -O3 -std=c++17 generate_short_check.cpp -o generate_short_check
./generate_short_check short20-check 20 ../dev/mini/refs/*.fna
g++ -O3 -std=c++17 generate_long_community.cpp -o generate_long_community
./generate_long_community hifi8-check hifi 8 .002 .0005 ../dev/mini/refs/*.fna
./generate_long_community ont8-check ont 12 .025 .015 ../dev/mini/refs/*.fna
```

The helper files named above are included unchanged as `checks/anchor_check.cpp`, `checks/kmer_check.cpp`, `checks/simulate_short.cpp` and `checks/simulate_long.cpp`, respectively. The short simulator uses seed 981397, 2x150-base reads, a normal insert distribution with mean 350 and SD 35, 0.3% substitutions, and 20x nominal depth. It generated 2,066,404 pairs / 619,921,200 bases. The long simulator uses seed 198561, random orientation, 11–19 kb lengths clipped to each reference record, and separate substitution and insertion/deletion probabilities. HiFi-like settings generated 16,544 reads / 247,527,383 bases at nominal 8x; ONT-like settings generated 24,819 reads / 372,686,697 bases at nominal 12x. The fixed quality characters in these synthetic inputs are not a realistic empirical quality model. Reads do not wrap across reference-record boundaries. The mixed manifest combines the controlled short and HiFi libraries.

```sh
/usr/bin/time -v assemble/run.sh ../dev/mini/manifest.tsv final-mini.fa 8 > final-mini.stdout 2> final-mini.log
/usr/bin/time -v assemble/run.sh short20-check/manifest.tsv final-short20.fa 8 > final-short20.stdout 2> final-short20.log
/usr/bin/time -v assemble/run.sh hifi8-check/manifest.tsv final-hifi8.fa 8 > final-hifi8.stdout 2> final-hifi8.log
/usr/bin/time -v assemble/run.sh ont8-check/manifest.tsv final-ont8.fa 8 > final-ont8.stdout 2> final-ont8.log
/usr/bin/time -v assemble/run.sh mixed-check/manifest.tsv final-mixed.fa 8 > final-mixed.stdout 2> final-mixed.log
for name in mini short20 hifi8 ont8 mixed; do
  ./devcheck2 "final-$name.fa" ../dev/mini/refs/*.fna > "final-$name.check.json" 2> "final-$name.check.log"
done
g++ -O1 -g -std=c++17 -fopenmp -pthread -fsanitize=address,undefined -fno-omit-frame-pointer assemble/assembler.cpp -o meridian-asan
for tech in short hifi all; do
  ASAN_OPTIONS=detect_leaks=1 ./meridian-asan "tiny paths/$tech.tsv" "tiny paths/$tech.fa" 1 assemble/stream.py > "tiny-$tech.stdout" 2> "tiny-$tech.log"
done
```

The tiny checks use tiled 150-base reads and 650–1,000-base long segments taken from supplied development sequence. They test singleton/empty graph partitions, gzip input, paths with spaces, ambiguous-base splitting, one CPU thread, and a manifest with all three technologies. They passed address and undefined-behavior sanitizers. Short output was one 985-base contig; long and all-technology outputs each contained three contigs totaling 2,300 bases.

Additional exact development commands:

```sh
/usr/bin/time -v env MW_INITIAL_K=25 assemble/run.sh ../dev/mini/manifest.tsv final-mini-k25.fa 8 > final-mini-k25.stdout 2> final-mini-k25.log
./devcheck2 final-mini-k25.fa ../dev/mini/refs/*.fna > final-mini-k25.check.json 2> final-mini-k25.check.log
/usr/bin/time -v env MW_INITIAL_K=25 assemble/run.sh short20-check/manifest.tsv final-short20-k25.fa 8 > final-short20-k25.stdout 2> final-short20-k25.log
./devcheck2 final-short20-k25.fa ../dev/mini/refs/*.fna > final-short20-k25.check.json 2> final-short20-k25.check.log
/usr/bin/time -v env MW_GRAPH_GB=.05 assemble/run.sh ../dev/mini/manifest.tsv memory-bound.fa 8 > memory-bound.stdout 2> memory-bound.log
python3 strain_probe.py
./generate_long_community strain-check/reads hifi 8 .002 .0005 strain-check/parent.fna strain-check/variant.fna
/usr/bin/time -v assemble/run.sh strain-check/reads/manifest.tsv strain-check.fa 8 > strain-check.stdout 2> strain-check.log
./devcheck2 strain-check.fa strain-check/parent.fna strain-check/variant.fna > strain-check.check.json 2> strain-check.check.log
/usr/bin/time -v env MW_NOREFINE=1 assemble/run.sh strain-check/reads/manifest.tsv strain-unrefined.fa 8 > strain-unrefined.stdout 2> strain-unrefined.log
./devcheck2 strain-unrefined.fa strain-check/parent.fna strain-check/variant.fna > strain-unrefined.check.json 2> strain-unrefined.check.log
for floor in .86 .88 .90; do
  /usr/bin/time -v env MW_REFINE_CONSERVATION="$floor" assemble/run.sh strain-check/reads/manifest.tsv "strain-floor$floor.fa" 8 > "strain-floor$floor.stdout" 2> "strain-floor$floor.log"
  ./devcheck2 "strain-floor$floor.fa" strain-check/parent.fna strain-check/variant.fna > "strain-floor$floor.check.json" 2> "strain-floor$floor.check.log"
done
/usr/bin/time -v assemble/run.sh hifi8-check/manifest.tsv release-hifi.fa 8 > release-hifi.stdout 2> release-hifi.log
./devcheck2 release-hifi.fa ../dev/mini/refs/*.fna > release-hifi.check.json 2> release-hifi.check.log
/usr/bin/time -v assemble/run.sh mixed-check/manifest.tsv release-mixed.fa 8 > release-mixed.stdout 2> release-mixed.log
./devcheck2 release-mixed.fa ../dev/mini/refs/*.fna > release-mixed.check.json 2> release-mixed.check.log
/usr/bin/time -v assemble/run.sh strain-check/reads/manifest.tsv release-strain.fa 8 > release-strain.stdout 2> release-strain.log
./devcheck2 release-strain.fa strain-check/parent.fna strain-check/variant.fna > release-strain.check.json 2> release-strain.check.log
ASAN_OPTIONS=detect_leaks=1 ./meridian-asan ../dev/mini/manifest.tsv asan-mini.fa 8 assemble/stream.py > asan-mini.stdout 2> asan-mini.log
ASAN_OPTIONS=detect_leaks=1 ./meridian-asan ont-check/manifest.tsv asan-ont.fa 8 assemble/stream.py > asan-ont.stdout 2> asan-ont.log
```

The initial `strain_probe.py` was generalized as the included `checks/simulate_strains.py`; it takes a reference filename, output directory and substitution probability. The tiny-input construction is provided as `checks/tiny_inputs.py`. Neither helper is part of assembly execution.

The source directory was copied to `fresh copy final`, explicitly excluding `meridian`, using Python `shutil.copytree`. An empty `fresh working dir` was created. The following commands verified an independent rebuild and execution from a different directory:

```sh
/usr/bin/time -v 'fresh copy final/build.sh' > fresh-build.stdout 2> fresh-build.log
(cd 'fresh working dir' && '../fresh copy final/run.sh' '../tiny paths/all.tsv' output.fa 1 > ../fresh-run.stdout 2> ../fresh-run.log)
/usr/bin/time -v 'fresh copy final/run.sh' ont8-check/manifest.tsv release-ont.fa 8 > release-ont.stdout 2> release-ont.log
./devcheck2 release-ont.fa ../dev/mini/refs/*.fna > release-ont.check.json 2> release-ont.check.log
g++ -O1 -g -std=c++17 -fopenmp -pthread -fsanitize=address,undefined -fno-omit-frame-pointer assemble/assembler.cpp -o meridian-asan-final
ASAN_OPTIONS=detect_leaks=1 ./meridian-asan-final hifi8-check/manifest.tsv asan-final-hifi.fa 8 assemble/stream.py > asan-final-hifi.stdout 2> asan-final-hifi.log
```

The independent build took 17.30 seconds with 471,060 KiB reported peak RSS. The copied entry point produced the expected three contigs / 2,300 bases from the tiny mixed manifest. Sanitizer checks on mini and a single-genome ONT-derived library completed without reported address, leak or undefined-behavior errors. The HiFi sanitizer run also completed without reported address, leak or undefined-behavior errors and produced the same 42 contigs / 31,084,200 bases as the release run.

The included generators were also exercised with these commands; the generalized strain helper reproduced 4,045,677 bases and 40,775 substitutions, and the regenerated tiny mixed case passed the final sanitizer binary:

```sh
python3 assemble/checks/simulate_strains.py ../dev/mini/refs/Bacillus_subtilis.fna strain-check .01
python3 assemble/checks/tiny_inputs.py ../dev/mini/refs 'tiny paths'
ASAN_OPTIONS=detect_leaks=1 ./meridian-asan-final 'tiny paths/all.tsv' 'tiny paths/final.fa' 1 assemble/stream.py > tiny-final.stdout 2> tiny-final.log
```

The last short-read correction applies the insert-size interval to zero-length graph bridges and removes an unintended minimum search length. After this correction, mini N50 changed from 1,271 to 1,264 and the controlled 20x library retained N50 61,112 with one fewer local anchor break (43 versus 44). The mixed output was unchanged. The reference-derived bridge regression tests positive, too-short, too-long, zero-length and reverse-orientation paths under address/undefined-behavior sanitizers; all passed.

The final source was copied again to `verified source copy`, excluding the executable. It built in 16.55 seconds with 469,900 KiB reported peak RSS. The copied entry point passed the tiny mixed case from a different working directory and the full controlled mixed-library run. Exact final regression commands were:

```sh
assemble/build.sh
/usr/bin/time -v assemble/run.sh ../dev/mini/manifest.tsv bounded-mini.fa 8 > bounded-mini.stdout 2> bounded-mini.log
./devcheck2 bounded-mini.fa ../dev/mini/refs/*.fna > bounded-mini.check.json 2> bounded-mini.check.log
/usr/bin/time -v assemble/run.sh short20-check/manifest.tsv bounded-short20.fa 8 > bounded-short20.stdout 2> bounded-short20.log
./devcheck2 bounded-short20.fa ../dev/mini/refs/*.fna > bounded-short20.check.json 2> bounded-short20.check.log
g++ -O1 -g -std=c++17 -fopenmp -pthread -fsanitize=address,undefined -fno-omit-frame-pointer assemble/checks/bridge_bounds.cpp -o bridge-bounds-asan
ASAN_OPTIONS=detect_leaks=1 ./bridge-bounds-asan ../dev/mini/refs/Bacillus_subtilis.fna > bridge-bounds-test.log 2>&1
/usr/bin/time -v 'verified source copy/build.sh' > verified-build.stdout 2> verified-build.log
(cd 'fresh working dir' && '../verified source copy/run.sh' '../tiny paths/all.tsv' verified-output.fa 1 > ../verified-run.stdout 2> ../verified-run.log)
/usr/bin/time -v 'verified source copy/run.sh' mixed-check/manifest.tsv bounded-mixed.fa 8 > bounded-mixed.stdout 2> bounded-mixed.log
./devcheck2 bounded-mixed.fa ../dev/mini/refs/*.fna > bounded-mixed.check.json 2> bounded-mixed.check.log
```

## Limits

The 40/80 Gbp libraries and 500/1,000-genome communities were not supplied and were not measured. The graph budget safeguard is an estimated allocation limit, not a measured large-community scaling result. Temporary disk usage can be several times the uncompressed read bases. Integer indexes limit a graph to fewer than 2^31 vertices and fewer than 2^32 edges or long-read anchors. Extremely large graphs may be reduced or rejected.

The mini dataset is a shallow short-read community: many correct blocks remain below the scorer's 2 kb contiguity-credit threshold. Sparse anchors lose some read-end sequence. Low coverage, repeats, strains and variable abundance can fragment assemblies or cause incorrect joins. Graph simplification and mixed-library redundancy removal can discard low-frequency alleles, closely related strains, or low-depth sequences. Short-read correction handles substitutions, not a general short-read indel error model. Mate pairing assumes corresponding FASTQ record order and inward-facing geometry.

Long-read functional measurements use simulations derived from supplied bacterial references. Real ONT/HiFi performance, systematic homopolymer errors, eukaryotic repeats, very low-depth eukaryotes, extreme read lengths and complex empirical strain mixtures have not been measured because suitable development inputs were not supplied. The two-strain substitution control does not cover structural variation or realistic strain abundance distributions. ONT and HiFi mixed manifests use the ONT overlap/polishing mode. Polishing skips layouts with fewer than two assigned reads or over 150 Mb. No explicit haplotype, species-bin, circular-origin or organelle reconstruction is performed. Circular-origin joins can still incur penalties against linear prepared references.

The development checker is approximate and cannot establish official correctness. No claim of outperforming the named comparison tools is made without those measurements.
