# GCTB
Genome-wide Complex Trait Bayesian analysis

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Version](https://img.shields.io/badge/version-2.5.5-blue.svg)](https://github.com/jianzeng/GCTB)

### Overview

[GCTB](http://cnsgenomics.com/software/gctb) is a versatile command-line software suite for complex trait analysis using genome-wide SNP data. It implements a family of Bayesian mixture models that jointly fit all SNP effects and supports both individual-level genotype and phenotype data as well as GWAS summary statistics. The suite includes:

* **(S)BayesS** – for estimating key genetic architecture parameters such as SNP-based heritability, polygenicity, and the relationship between effect sizes and minor allele frequencies. 
  - Individual-level: [doi: 10.1038/s41588-018-0101-4](https://doi.org/10.1038/s41588-018-0101-4)
  - Summary-level: [doi: 10.1038/s41467-021-21446-3](https://doi.org/10.1038/s41467-021-21446-3)

* **(S)BayesR and (S)BayesRC** – for polygenic score prediction, with (S)BayesRC incorporating functional genomic annotations.
  - (S)BayesR: [doi: 10.1038/s41467-019-12653-0](https://doi.org/10.1038/s41467-019-12653-0)
  - (S)BayesRC: [doi: 10.1038/s41588-024-01704-y](https://doi.org/10.1038/s41588-024-01704-y)

* **GWFM** – for genome-wide fine-mapping of causal variants. [doi:10.1101/2024.07.18.24310667](https://doi.org/10.1101/2024.07.18.24310667)

### Requirements

* **Operating System**: Linux or macOS
* **Compiler**: C++ compiler with C++11 support (e.g., g++, clang++)
* **Dependencies**:
  - [OpenMP](https://www.openmp.org/) (for parallel computing)
  - [Eigen3](http://eigen.tuxfamily.org/index.php?title=Main_Page) (header-only library, no compilation needed)
  - [Boost](http://www.boost.org/users/download) (header-only library, no compilation needed)

### Clone the Repository

Clone the GCTB repository using one of the following methods:

**Using HTTPS:**
```bash
git clone https://github.com/jianzeng/GCTB.git
cd GCTB
```

**Using SSH:**
```bash
git clone git@github.com:jianzeng/GCTB.git
cd GCTB
```

**Note**: If you want to work with a specific branch (e.g., `dev` for development version), you can switch to it after cloning:
```bash
git checkout dev
```

### Installation

#### Linux

1. Download [Eigen3](http://eigen.tuxfamily.org/index.php?title=Main_Page) and [Boost](http://www.boost.org/users/download)
2. Edit the paths to Eigen3 and Boost in `scr/Makefile`:
   ```makefile
   EIGEN = /path/to/eigen-3.4.0
   BOOST = /path/to/boost_1_81_0
   ```
3. Load OpenMP library (consult your system administrator if needed)
4. Compile:
   ```bash
   cd scr
   make
   ```
5. The compiled binary `gctb` will be in the `scr/` directory

#### macOS

1. Install dependencies using Homebrew:
   ```bash
   brew install libomp
   brew install eigen
   brew install boost
   ```
2. Edit the paths in `scr/Makefile` to point to the Homebrew-installed libraries, or use the system paths
3. Compile:
   ```bash
   cd scr
   make
   ```

**Note**: If you encounter compilation errors, ensure that:
- OpenMP is properly installed and linked
- Eigen3 and Boost paths are correctly specified in the Makefile
- Your compiler supports C++11 standard

### Quick Start

#### Individual-level analysis (BayesS)

```bash
gctb --bfile data/genotype \
     --pheno data/phenotype.phen \
     --bayes S \
     --out results/bayess
```

#### Summary-level analysis (SBayesR)

```bash
gctb --gwas-summary data/summary.ma \
     --ldm-eigen data/ldm \
     --sbayes R \
     --out results/sbayesr
```

### Documentation

* **Tutorial**: See `tutorial/GCTB_tutorial.Rmd` for a comprehensive tutorial with examples
* **Online Documentation**: [https://gctbhub.cloud.edu.au/software/gctb/#Tutorial](https://gctbhub.cloud.edu.au/software/gctb/#Tutorial)
* **Website**: [http://cnsgenomics.com/software/gctb](http://cnsgenomics.com/software/gctb)

### Key Features

* Supports both individual-level and summary-level (GWAS) data
* Multiple LD matrix formats: full, block, sparse, and eigen-decomposed
* Efficient low-rank approximations for large-scale analyses
* Multi-chain MCMC for improved convergence assessment
* Annotation-stratified analysis (SBayesRC)
* Genome-wide fine-mapping (GWFM)

### Citation

If you use GCTB in your research, please cite the relevant publications:

* **BayesS**: Zeng et al. (2018) Nature Genetics. [doi: 10.1038/s41588-018-0101-4](https://doi.org/10.1038/s41588-018-0101-4)
* **SBayesS**: Zeng et al. (2021) Nature Communications. [doi: 10.1038/s41467-021-21446-3](https://doi.org/10.1038/s41467-021-21446-3)
* **SBayesR**: Lloyd-Jones et al. (2019) Nature Communications. [doi: 10.1038/s41467-019-12653-0](https://doi.org/10.1038/s41467-019-12653-0)
* **SBayesRC**: Zeng et al. (2024) Nature Genetics. [doi: 10.1038/s41588-024-01704-y](https://doi.org/10.1038/s41588-024-01704-y)
* **GWFM**: Zeng et al. (2024) bioRxiv. [doi:10.1101/2024.07.18.24310667](https://doi.org/10.1101/2024.07.18.24310667)

### License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

### Contact

For inquiries, please contact: **Jian Zeng** <j.zeng@uq.edu.au>

### Version

Current version: **2.5.5** (Last updated: December 12, 2025)

### Check block LD construction

From the project root run `python3 tests/block_ld.py scr/gctb` with a compiled
OpenMP binary. The test builds 64 disjoint, uneven blocks from a deterministic
synthetic BED panel. It checks coverage, dimensions and correlation values,
then compares all generated files across serial and repeated four-thread
builds. Use `--reference /path/to/previous/gctb` for a serial reference from
an earlier build with the same toolchain. This test covers LD generation
from individual genotypes. It does not exercise eigen decomposition or MCMC.

### Repeating a GWFM fit

The tempered Gibbs step visits eligible LD neighbourhoods in ascending
marker index. The sampler checks membership as it reaches each
neighbourhood because an earlier update can change an overlapping set.
Previously the addresses of the allocated marker objects determined
the order. This correction can change a particular seeded trajectory.

For a reproducibility check use the same binary, input order and environment,
a nonzero seed, and one thread. Run `python3 tests/seeded_gwfm.py scr/gctb`
to compare three fresh processes and a changed-seed control on synthetic
high-LD pairs. Different thread counts, schedulers or numerical libraries
can give different trajectories. Repeatability alone cannot establish mixing.

### Scalar posterior diagnostics

The scalar summaries in `.parRes` use centered, double-precision online
moments. In earlier builds the subtraction of two large squared quantities
could yield a negative variance and a missing SD, particularly for the
number of variants assigned to the null component. It could also distort
the reported Gelman–Rubin statistic. Regenerate affected scalar summaries
from a fresh fit. The sampler, mixture selection and per-variant summaries
keep their existing calculations.

For a joint GWFM fit, the SD describes the variation of the per-iteration
chain averages. The Gelman–Rubin statistic uses individual chains.
GCTB keeps its existing population variance convention across chains for
joint fits and the sample variance convention for separately fitted chains.
If every chain is constant, identical constants give 1 and differing
constants give infinity. A single retained iteration per chain gives an
undefined statistic. A constant value of 1 alone cannot establish mixing.

With `--write-mcmc-txt`, each data row of `CoreParameters.mcmcsamples.txt`
now contains one block per chain in chain order. Each block follows the
parameter order in the header. Earlier multi-chain builds could write
extra, invalid fields when indexing scalar samples. Regenerate those files
before computing diagnostics.

Run `python3 tests/scalar_diagnostics.py scr/gctb` to check SBayesRC and
GWFM count summaries against the saved draws. Adding
`--reference /path/to/previous/gctb` checks that SNP results and binary
effect samples match across builds, along with GWFM credible sets.

### Chain files and credible sets

Both text and binary sample writers now follow exactly the draw collection
rule. Using one-based iteration numbers, the iteration must exceed burn-in
and be divisible by the thinning interval. With multiple chains the row
order is retained draw, then chain. Empty sparse rows are valid.

Previous writers could emit uninitialised data before the first draw and
repeat the preceding sample on skipped iterations. The old reader could
also duplicate the last record at end of file. Regenerate affected chain
files and any credible sets or other statistics computed by reading them.
The writer correction leaves the in-memory posterior accumulators unchanged.
The reader rejects incomplete records, invalid indices, nonfinite values,
and duplicate coordinates. A legacy stream without a declared nonzero
count cannot reveal a missing tail of whole records using its header alone.

### Eigen mixture update performance

The low-rank SBayesR and SBayesRC updates now allocate the working
coefficient, log weight and sampling probability vectors once per LD block.
The underlying sampler also runs in GWFM. The vectors are private to each
block, sized from the model and overwritten for every visited variant.
Keeping the probability vector in the sampler's input type avoids an
additional temporary copy. The calculation order and random draws stay
unchanged. Benchmark against the same version of the draw writer and
tempered sampler so that a reproduction fix cannot appear as a speedup.
