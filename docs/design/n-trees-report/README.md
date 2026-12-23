# The number-of-trees study: the report

[report.pdf](report.pdf) is the report of the study registered in `docs/plans/n-trees-study.md`: 75 trees against 200 in `bart()`.

| File | What it is |
|:--|:--|
| `report.tex` | the report's source |
| `results/full.csv.gz` | one line per fit, 13,962 lines |
| `results/timing.csv.gz` | one line per clean timing |
| `registered-report.txt` | what the protocol's `report` action printed |
| `compare.R` | every comparison, from the fits, with the functions of the evaluation suite (`benchmarks/R/evaluation/`) |
| `check.R` | holds those comparisons against `registered-report.txt` |
| `numbers.R`, `extra.R` | every number in the text, and the tables |
| `figures.R` | the figures |

`check.R` lists 4 intervals as not found; they are ties at the fifth decimal, rounded the other way.

## Building it again

The scripts need dbarts installed and write beside themselves; what they write is not tracked. From this directory:

    Rscript compare.R
    Rscript check.R
    Rscript numbers.R
    Rscript extra.R
    Rscript figures.R
    pdflatex report.tex    # three times

The study's code is that of commit 310c8f33743a. `compare.R` sources the evaluation suite as it stands in this tree; if the suite has since changed, run the scripts in a checkout of that commit with this directory copied into it.

## The raw fits

The fitted objects (1.6 GB) are not tracked: they are in the untracked `scratch/n-trees-runs/` of the maintainer's checkout, and the commands of the protocol's appendix, `docs/plans/n-trees-study-appendix.md`, make them again.
