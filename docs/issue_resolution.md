# Issue Resolution Documentation

## Introduction

This document provides an overview of the issues identified during the development process and the corresponding resolutions.

## Table of Contents

1. [BedTools merge: 0-len interval wrongly merged](#issue-1)
2. [Addition of pseudocount to fill the mutational profile](#issue-2)
3. [Incomplete coverage of subgenic element raises error in expanded panel building](#issue-3)
4. [CDKN2A missing in dNdScv covariates file](#issue-4)
5. [Panel building runs out of memory on large panels](#issue-5)

## 1. BedTools merge: 0-len interval wrongly merged  <a name="issue-1"></a>

The `BedTools merge` command adds a -1 and a +1 to 0-len interval when merged. This does not happen if the line is not merged to anything.


- Example:
```sh
>> cat test.bed
chr1       119915306       119915306
..    ...    ....
chr1       119916711       119916711

>> bedtools merge -i test.bed
chr1    119915305       119916712  # expected 119915306 119916711
```

This is already known by the devs of bedtools [arq5x/bedtools2#359](https://github.com/arq5x/bedtools2/issues/359#issuecomment-2066711835)

### Processes affected:
- `CREATEPANELS:*`


### GitHub tracking
- **GitHub Issue:** [bbglab/deepCSA#82](https://github.com/bbglab/deepCSA/issues/82)
- **GitHub PR (Resolution):** [bbglab/deepCSA#88](https://github.com/bbglab/deepCSA/pull/88)

### Resolution <a name="resolution"></a>

A dirty and quick solution was decided: Adding a line of awk that transform the output of bedtool merge into the expected coordinates.

```sh
awk 'BEGIN { FS = "\\t"; OFS = "\\t" } { if (\$2 != \$3) { \$2 += 1 ; \$3 -= 1 } else { \$2 = \$2 ; \$3 = \$3 }; print }' > [filename].bed
```


## 2. Addition of pseudocount to fill the mutational profile <a name="issue-2"></a>

When having few mutations some of the 96 channels might not have any mutation just by the fact that we have not sampled enough mutations.

### Processes affected:
- `COMPUTEPROFILE` and `COMPUTEMATRIX`
- Also all the processes or analysis downstream that use information from these two steps.

### GitHub tracking

- **GitHub Issue:** [Link to GitHub Issue](https://github.com/bbglab/deepCSA/issues/100)


### Resolution <a name="resolution"></a>
Add the pseudocount to the profile after normalization.

Specifically add one third of the smallest non-zero value of the normalized profile.

```py
    # normalize
    mut_probability = mut_probability / mut_probability.sum()

    # if there is any channel with 0 probability we need to add a pseudocount
    if not all(mut_probability[sample_name].values > 0):
        # find the minimum value greater than 0
        min_value_non_zero = mut_probability[mut_probability > 0].min()
        # print(min_value_non_zero)

        # add a dynamic pseudocount of one third of the minimum number greater than 0
        mut_probability = mut_probability + (min_value_non_zero / 3)

    mut_probability = mut_probability / mut_probability.sum()
```



## 3. Incomplete coverage of subgenic element raises error in expanded panel building <a name="issue-3"></a>

This becomes a problem when subgenic elements that are not fully covered by the consensus exons panel are excluded from the resulting expanded regions file.

### Processes affected:
- `EXPANDREGIONS`


### GitHub tracking

- **GitHub Issue:** [Link to GitHub Issue](https://github.com/bbglab/deepCSA/issues/363)
- **GitHub PR (Resolution):** [Link to GitHub PR](https://github.com/bbglab/deepCSA/pull/373)

### Resolution <a name="resolution"></a>

The solution is to include the covered portions of a region in the expanded panel even if the region is only partially covered. This ensures representation of all elements in downstream analyses, but it does not guarantee full comparability between runs because different sample groups may yield different panel and subgenic-region definitions.

## 4. CDKN2A missing in dNdScv covariates file <a name="issue-4"></a>

When trying to match CDKN2A to the gene names in the dNdScv covariates file it is missing. This is because there are the two isoforms of it corresponding to two different proteins:

- "ENSP00000462950" ~ "CDKN2A.p14arf",

- "ENSP00000307101" ~ "CDKN2A.p16INK4a" <---- This one!

### Processes affected:

- `DNDSRUN`

### GitHub tracking

- **GitHub PR (Resolution):** [https://github.com/bbglab/deepCSA/pull/465](https://github.com/bbglab/deepCSA/pull/465)

### Resolution <a name="resolution"></a>

What we did in this PR is to rename the row of `CDKN2A.p16INK4a` in the covariates file to CDKN2A and we removed the row for `CDKN2A.p14arf` this way we avoid the ambiguity, but at the expenses of losing information from these second protein version of CDKN2A.

## 5. Panel building runs out of memory on large panels <a name="issue-5"></a>

`create_panel_versions.py` and `create_consensus_panel.py` streamed their inputs
with `polars.read_csv_batched(path, batch_size=N)`, on the assumption that
`batch_size` bounded peak memory. It does not: `read_csv_batched` materialises
the **entire** file before yielding the first batch. A 14 GB panel therefore
failed with `OSError: Cannot allocate memory (os error 12)` inside
`polars/io/csv/batched_reader.py`, before any batch was returned.

Two related traps were found while investigating:

- `pl.read_csv(path, n_rows=0)` — used to read just the header of the depths
  table — also materialises the whole file.
- `skip_rows` / `n_rows` re-reads from byte 0 on every call, making a chunked
  loop O(n²).

The underlying memory growth is the jemalloc arena-retention issue tracked in
[pola-rs/polars#22871](https://github.com/pola-rs/polars/issues/22871), fixed in
Polars `1.41.2`. Because jemalloc is statically linked into `polars.abi3.so`
with its symbols stripped, `malloc_trim(0)` cannot reach it and
`pl.release_unused_memory()` does not exist in the pinned version.

### Processes affected:

- `CREATECAPTUREDPANELS`
- `CREATECONSENSUSPANELS*`

### GitHub tracking

- **GitHub Issue:** [pola-rs/polars#22871](https://github.com/pola-rs/polars/issues/22871)
- **GitHub PR (Resolution):** [pola-rs/polars#27797](https://github.com/pola-rs/polars/pull/27797)

### Resolution <a name="resolution"></a>

Both scripts now read their inputs in fixed-size chunks: a plain Python
`readline()` loop feeding `pl.read_csv(io.StringIO(header + chunk))` per chunk,
with an explicit schema so `POS` stays `Int64`. Peak RSS stays flat at
130–140 MB across 224M rows, and a 14 GB panel completes at ~370 MB under an
8 GB `ulimit -v` cap. The header is read with a single `readline()` instead of
`pl.read_csv(..., n_rows=0)`.

`scan_csv` + `sink_csv` was tried and rejected: it is genuinely lazy but
re-scans the file once per output version (6 passes for the panel versions),
using 1535 MB on a 442 MB input — worse than the original.

Full measurements and the rejected alternatives are in
[panel_memory.md](panel_memory.md).

## Conclusion

In this document, we have documented the issues identified during development and their corresponding resolutions.
