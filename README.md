# ViralSTEP: Viral Syndromic Target Enrichment Pipeline

ViralSTEP designs hybridization probes (baits) for target enrichment of viruses from complex
samples. Reference virus genomes are classified by family and host, tiled into candidate baits,
then filtered by physical properties, syndromic grouping, cross-hybridization against non-viral
targets, sequence redundancy and host range. A statistics branch summarizes a finished bait set by
virus family, GC content, melting temperature, and depth and breadth of coverage against intended
targets.

## Citation

Nasir JA, Baker SJC, Hackenberger D, Surette MG, Kozak RA, Mubareka S, McArthur AG. Viral
Syndromic Target Enrichment Pipeline (ViralSTEP): design and initial validation for clinically
relevant virus bait capture associated with respiratory symptomology. *Manuscript in preparation.*

Please also cite the third-party software ViralSTEP invokes, listed under
[Dependencies](#dependencies).

## License

ViralSTEP is released under the MIT License — see [LICENSE.txt](LICENSE.txt).

The bundled submodules are **not** covered by that license and carry their own terms:

| Submodule | Source | Terms |
|---|---|---|
| BaitsTools | [campanam/BaitsTools](https://github.com/campanam/BaitsTools) | [Smithsonian Institution terms of use](https://www.si.edu/termsofuse) |
| VHost-Classifier | [Kzra/VHost-Classifier](https://github.com/Kzra/VHost-Classifier) | MIT |

## Installation

ViralSTEP is a UNIX command-line tool. Clone the repository with its submodules:

```
git clone --recursive https://github.com/jaleezyy/viralstep.git
cd viralstep
```

If you already cloned without `--recursive`:

```
git submodule update --init --recursive
```

Create and activate the conda environment:

```
conda env create -f viralstep.yml
conda activate viralstep
```

Confirm the entry point runs:

```
./viralstep help
```

### Dependencies

Most dependencies are installed by `viralstep.yml`, including Python 3.8, Ruby, R, BLAST+,
KronaTools, TaxonKit, KMA, Bowtie2, SAMtools, BEDTools, BBMap, Biopython, pandas and matplotlib.

Two things are **not** installed by the environment file and must be set up separately:

- **OligoArrayAux** (`melt.pl`), required by `viralstep tmbaits` and `viralstep physprop` for
  thermodynamic melting-temperature calculation. Available from
  [unafold.org](http://www.unafold.org/). It must be on your `PATH`.
- **The NCBI nucleotide (`nt`) BLAST database**, required by `viralstep crosshybaits`, which expects
  it in `scripts/blastdb`. Download it with `viralstep downloadblastdb`. Alternatively, skip the
  BLAST step by supplying pre-computed BLAST results with `crosshybaits -b`.

Before first use, download the NCBI taxonomy files TaxonKit needs:

```
./viralstep updatetax
```

`viralstep humanwgc` and `viralstep vhost_filter` need the Virus-Host DB file. Fetch or refresh it
with `./viralstep vhost_update`.

## Quick start

The example below reproduces the human respiratory whole genome capture (HR-WGC) bait set from the
manuscript, starting from a FASTA file of reference virus genomes with NCBI-style headers.

Classify the references and filter to mammalian viruses:

```
./viralstep generatedb -i references.fasta -o db_intermediate
./viralstep vhost_filter -i references.fasta -o mammalian.fasta -c references_db.csv
```

Tile and filter candidate baits:

```
./viralstep tilebaits --default-ncbi -i mammalian.fasta -o tiled
./viralstep tmbaits -i tiled.fasta -min 65 -max 95
./viralstep syndromicbaits -i tiled_tm.fasta -l references_db.csv -o respiratory.fasta -f respir
./viralstep crosshybaits -i respiratory.fasta -o no_crosshyb.fasta -t 8
./viralstep humanwgc -i no_crosshyb.fasta -l references_db.csv -o human.fasta
./viralstep redundbaits -i human.fasta -o final_baits.fasta -t 8
```

`--default-ncbi` applies the preset used for the published bait set: `--length 80 --offset 20
--complete --noNs --mingc 25.0 --maxgc 55.0 --ncbi`. Note that these differ from the tool's own
argument defaults (`--length 120 --offset 60 --mingc 30.0 --maxgc 50.0`), which apply when the
preset is not used.

Summarize the finished bait set:

```
./viralstep physprop -i final_baits.fasta -o phys_prop.txt
./viralstep classify -i final_baits.fasta -l references_db.csv -o final_baits_db.csv
./viralstep proportion -i final_baits_db.csv -o breakdown
./viralstep coverage -i final_baits.fasta -d final_baits_db.csv -r targets.fasta -t 8
./viralstep plots -o plots_out -p phys_prop.txt -f breakdown_families.txt -c merged_coverage.txt
```

Accepted syndrome terms for `syndromicbaits` and `plots` are `all`, `respir` (respiratory),
`blood`, `gastro` (gastrointestinal), `human`, `csf` (cerebrospinal fluid), `urine`, `sjf` (skin or
joint fluid) and `special` (special pathogens, zoonotic and vector-borne). A comma-separated list of
virus families can be given instead.

## Bait sets

Published bait sets are in [`proposed_bait_sequences/`](proposed_bait_sequences):

| File | Bait set |
|---|---|
| `chapter3-hr-wgc.fasta` | Human respiratory whole genome capture (HR-WGC) |
| `chapter4-evobaits.fa` | EvoBaits |

## EvoBaits

[`evobaits/`](evobaits) holds the EvoBaits extension, which designs baits from ancestral sequence
reconstruction rather than from extant reference genomes. Its scripts are run directly for now;
see [`evobaits/README.md`](evobaits/README.md). Future work will expose them as
`viralstep evobaits`.

## Command reference

```
usage: viralstep <command> [<args>]

Accepted commands (add -h/--help after command for more details):
        ---------------------------------------------------------------------------------------
        Download Software, Packages, Public Databases
        ---------------------------------------------------------------------------------------
        download         Download all required software, language interpreters, and packages (i.e., R, Python, Ruby, Perl) (NOT IMPLEMENTED)
        downloadvhost    Download VHost-Classifier and update corresponding Virus-Host DB file (NOT IMPLEMENTED)
        downloadbaits    Download required software and packages for bait tiling and filtering (i.e., BaitsTools) (NOT IMPLEMENTED)
        downloadblastdb  Download (or update existing) BLASTn database (only nt)
        downloadstats    Download required software and packages for summary statistics and plots (NOT IMPLEMENTED)

        ---------------------------------------------------------------------------------------
        Classification
        ---------------------------------------------------------------------------------------
        updatetax        Update required taxonomy files for Taxonkit (will install to $HOME/.taxonkit)
        generatedb       From a given FASTA file, generate classification database file (.csv)
        classify         Using an existing database file (.csv), create a separate database file (.csv) for a given FASTA file

        ---------------------------------------------------------------------------------------
        VHost-Classifier (https://github.com/Kzra/VHost-Classifier; PMID: 30824917)
        ---------------------------------------------------------------------------------------
        vhost_update     Update Virus-Host DB file (will default to VHost-Classifier location)
        vhost_filter     Invoke VHost-Classifier for a given FASTA file (filters for Mammalian)

        ---------------------------------------------------------------------------------------
        Bait Design
        ---------------------------------------------------------------------------------------
        baits            Run default bait design protocol for a given FASTA file (NOT IMPLEMENTED)
        tilebaits        Run BaitsTools (tilebaits) for given input FASTA, bait length, offset, GC Content range
        tmbaits          Run melting temperature filter for given FASTA and temperature range (inclusive)
        syndromicbaits   Run syndromic filter for given FASTA, classification database file, and desired syndrome
        crosshybaits     Run cross-hybridization filter for viral bait set
        redundbaits      Run filter to remove highly similar (sequence space) baits
        humanwgc         Run filter to remove non-human virus targeting baits (uses Virus-Host DB)
        normalize        Generate a randomized subset bait set with a maximum number of sequences per virus family (EXPERIMENTAL)

        ---------------------------------------------------------------------------------------
        Statistics
        ---------------------------------------------------------------------------------------
        stats            Run all modules for bait statistics given a bait set FASTA file (NOT IMPLEMENTED; run the modules below individually)
        proportion       Breakdown bait set by virus family and Baltimore classifiers (i.e., +ssRNA, dsDNA, etc.)
        physprop         Calculate GC Content and melting temperature for a given FASTA file with baits
        coverage         Calculate depth and breadth of coverage for a given bait set FASTA (optionally provided reference)
        plots            Generate summary virus family coverage plots

        ---------------------------------------------------------------------------------------
        General
        ---------------------------------------------------------------------------------------
        help             Display this help page
```

## Status and known limitations

ViralSTEP is research software. The individual design and statistics filters are the parts used to
build the published bait sets and are the parts to rely on.

- If the conda environment is not active, `./viralstep` fails with a misleading error. The import
  block falls back to a second import path when the first raises `ModuleNotFoundError`, so a missing
  dependency such as Biopython is reported as `No module named 'classification'` rather than as the
  missing dependency it is. If you see that message, run `conda activate viralstep` and try again.
- The convenience wrappers `download`, `downloadvhost`, `downloadbaits`, `downloadstats`, `baits`
  and `stats` are not implemented and do nothing. Run the individual commands instead.
- `normalize` is experimental.
