# Day 06 – Comparing groups: which genes go up or down?

I copied my day05 solution (the TPM calculator with its tests, which lives in [day04](../day04/))
into this folder and added a new feature: **comparing two groups of samples** (e.g. control vs treated)
using the **log2 fold change**.

## The new feature

TPM tells us how much of each gene there is in each sample. The next question in an RNA-seq
experiment is usually: *which genes change between conditions?*

1. **Groups** are found automatically from the sample names: everything before the last `_`
   is the group (`control_1`, `control_2` → `control`; `treated_1`, `treated_2` → `treated`).
2. For each gene I take the **mean TPM** of each group.
3. **log2 fold change** = log2((mean treated + 1) / (mean control + 1))
   - `1` = twice as high, `-1` = half, `0` = no change.
   - The `+ 1` (a "pseudocount") avoids dividing by zero for genes with 0 TPM.
4. Genes with log2FC ≥ 1 are marked **up**, ≤ −1 **down** (at least a 2-fold change).
   The table is sorted from the most up to the most down.

On the web page you choose which two groups to compare, and the up genes are shown in red
and down genes in blue. The command line version prints the comparison of the first two groups.

Result for the example data (`treated vs control`):

```
gene          log2FC  change
IL6             3.75  up
CDKN1A          2.69  up
ALB             2.27  up
TP53            1.49  up
GAPDH          -0.18  -
VIM            -0.18  -
ACTB           -0.18  -
MYC            -1.80  down
```

This matches what I designed the made-up data to show: a stress / DNA-damage response
(TP53, CDKN1A and IL6 up, MYC down) while the housekeeping genes (GAPDH, ACTB) stay the same.
Note that this is only a fold change – with real data you would also need a statistical test
(e.g. DESeq2) to know if a change is significant.

## Files

- [tpm.py](tpm.py) – business logic. New functions: `group_samples`, `log2_fold_change`, `compare_groups`.
- [tpm_web.py](tpm_web.py) – Flask web app, now with the group choice and the comparison table.
- [counts.csv](counts.csv) – example data (made-up counts).
- [test_tpm.py](test_tpm.py), [test_tpm_web.py](test_tpm_web.py) – the day05 tests plus 15 new ones
  for the new feature (32 tests in total).
- [requirements.txt](requirements.txt) – the 3rd party libraries: `flask` and `pytest`.

## How to run

From the root of the repository:

```
pip install -r day06/requirements.txt
python day06/tpm.py
python -m pytest day06 -v
```

Web application:

```
cd day06
python tpm_web.py
```

then open http://127.0.0.1:5000/ and click **Calculate TPM**. Press `Ctrl-C` to stop it.

## Choices I made

- **Groups from sample names** instead of asking the user to assign each sample – the usual naming
  (`condition_replicate`) already contains the information, and it keeps the page simple.
- **Mean of replicates + pseudocount 1** – simple and easy to check by hand.
- **Threshold of 2-fold** (|log2FC| ≥ 1) – a common cut-off for "changed" genes.
- The calculation is in `tpm.py`, not in the web app, so the command line, the web page and the
  tests all use the same code.

## Interaction with AI

I used Claude (an AI assistant) to write the feature and the tests, then ran the tests, opened the
page in the browser and checked that the results make biological sense.

Prompt: "Copy my day05 TPM calculator to day06 and add an interesting feature: compare two groups
of samples (e.g. control vs treated) with the log2 fold change, mark genes that go up or down,
show it on the web page with colors, and add tests and a requirements.txt."

While writing the tests, one of my new tests failed. It turned out the test itself was wrong:
it used only one gene, and with one gene the TPM is always 1,000,000, so nothing can change.
I fixed the test by adding a second gene.

## Issues I opened on other students' repositories

- Sarah Borni: https://github.com/sarahbrnai/Course-assignment/issues/1
- Daniel Geller Zhornist: https://github.com/danigeller/python-coursework/issues/1
