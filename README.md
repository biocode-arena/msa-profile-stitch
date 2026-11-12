# Profile Stitch

Aligns protein families by progressive profile alignment and single-sequence refinement.

| Fact | Value |
| --- | --- |
| Category | msa |
| Built by | GPT-5.6 Luna (xhigh) |
| Source | C++; 477 lines of code |

Rank 20 of 26 in the msa Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 34.0 | 51.4 |
| Quality | 42.5 | 58.9 |
| Speed | 8.6 | 36.0 |

## How it works

![Profile Stitch, msa, 11 stages: Compare residue words; Blend local guide scores; Choose the next cluster pair; Set profile gap costs; Score profile columns; Align the chosen profiles; Join rows along the traceback; Choose a central sequence; Build a center-star alignment; Select the scoring winner; Realign each sequence](docs/flow.svg)

*Figure 1. How Profile Stitch works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

Builds an average-linkage guide from k-mer similarity and selected local alignment scores, then merges profiles with affine gaps and occupancy-weighted residue scores.
For families of at most 20 sequences, it also evaluates a center-star alignment and retains the better internal score.
Up to two leave-one-out refinement passes accept score-improving realignments.

## Design compared with established tools

![Profile Stitch ranks 20 of 26 in msa (Combined 34.0, SOTA baseline 51.4). It uses 12 ontology methods; 1 are outside the reference library (1 published in field).](docs/ontology.svg)

*Figure 2. Profile Stitch beside the established msa tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to Profile Stitch. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for msa.

### Run it on your own data

You need the protein sequences of one family as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `in.fasta` | The unaligned protein sequences of one family as FASTA text, not compressed. Each header line holds only the sequence name, and each name occurs once. |

The benchmark families held 4 to 142 sequences; larger families are untested.
If the headers of your sequences carry a description after the name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' family.fasta > in.fasta
```

Build the tool once:

```bash
(cd msa-profile-stitch/tool && bash build.sh)
```

Run the tool with three arguments: the input file, the output file and the number of threads.
Give both files with their full paths, as the benchmark did, because a tool may change its directory before it opens them.

```bash
bash msa-profile-stitch/tool/run.sh "$PWD/in.fasta" "$PWD/out.afa" 8
```

`out.afa` is the alignment as FASTA text: each input sequence under its name, with `-` for gaps, and all rows of the same length.
The order of the sequences can differ from the input, and the tool may change the case of the letters.
The tool aligns one family in one run; for several families, run it once for each file.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `30f79bbb528c24cb4b24207ed195f1740aabaceb739e93129adcfc3973482401`.
Catalog key: `msa/agent/gpt-5.6-luna-xhigh-cpu-20260909`.

Code overlap with established packages: 0.4%.


## License

See [LICENSE](LICENSE).
