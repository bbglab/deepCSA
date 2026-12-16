# Panel building: memory and chromosome-filtering decisions

This document records the reasoning behind the changes to the panel-building
steps (`CREATECAPTUREDPANELS`, `CREATECONSENSUSPANELS*`, `FILTERDEPTHS`). It is
intended as a reference for future maintainers: it explains *why* the code looks
the way it does, not just what it does.

## 1. Why the panel scripts do not use `polars.read_csv_batched`

Both `bin/create_panel_versions.py` and `bin/create_consensus_panel.py` used to
stream their inputs with `pl.read_csv_batched(path, batch_size=N)`. The
assumption was that `batch_size` bounded peak memory. **It does not.**

`read_csv_batched` materialises the *entire* file before yielding the first
batch. Measured on Polars 1.33.1:

| Input | `batch_size` | Rows returned by the first `next_batches(1)` |
|---|---|---|
| 442 MB panel | 50,000 | 109,337 |
| 14 GB panel | 50,000 | `OSError: Cannot allocate memory (os error 12)` |

The failure happens inside `polars/io/csv/batched_reader.py` (`PyBatchedCsv.new`),
i.e. before any batch is handed back. Under an 8 GB `ulimit -v` the 14 GB panel
cannot be read at all.

Two related traps were found while investigating:

- **`pl.read_csv(path, n_rows=0)` also materialises the whole file.** This was
  used to read just the header (to discover the sample columns of the depths
  table). It was the hidden blocker that kept the 14 GB test failing even after
  the main loop had been fixed.
- **`skip_rows` / `n_rows` re-reads from byte 0 on every call**, making a
  chunked loop O(n²). Peak memory climbed to 1.7 GB on a 442 MB input.

### The approach that works

Read the lines in plain Python and parse each chunk with `pl.read_csv`:

```python
with open(path) as fh:
    fh.readline()                      # skip the header
    while True:
        lines = []
        for _ in range(chunk_size):
            line = fh.readline()
            if not line:
                break
            lines.append(line)
        if not lines:
            break
        chunk = pl.read_csv(
            io.StringIO(header_line + "".join(lines)),
            separator="\t",
            schema=schema,
            infer_schema_length=0,
        )
        yield chunk
```

The header line is prepended to every chunk so each chunk parses as a
self-contained CSV. `schema` is passed explicitly: with `infer_schema_length=0`
every column would otherwise be read as `String`, which breaks the numeric `POS`
comparisons and the `Int64` depth casts downstream.

Measured result: RSS stays flat at 130–140 MB across 224M rows.

### Alternatives that were tried and rejected

| Approach | Outcome |
|---|---|
| `scan_csv` + `sink_csv` | Genuinely lazy, but re-scans the file once per output version (6 passes for the panel versions). 1535 MB on a 442 MB input — worse than the original. |
| `skip_rows` / `n_rows` loop | O(n²); 1.7 GB peak on a 442 MB input. |
| `_RJEM_MALLOC_CONF="dirty_decay_ms:0,muzzy_decay_ms:0"` | Reduces peak (1029 → 747 MB) but costs ~25% runtime and does not eliminate growth. |
| `malloc_trim(0)` via `ctypes` | No effect — see below. |

### Why the allocator tuning did not help

Polars statically links jemalloc into `polars.abi3.so` (verified: `strings`
finds `arenas.dirty_decay_ms`, `opt.dirty_decay_ms`, `jemalloc_bg_thd`; `nm -D`
shows only 6 exported symbols and no `mallctl` / `je_` / `mi_` references).
Because the symbols are stripped, `malloc_trim(0)` cannot reach it and
`pl.release_unused_memory()` does not exist in 1.33.1.

This is the same issue tracked in
[pola-rs/polars#22871](https://github.com/pola-rs/polars/issues/22871)
("Memory leak (starting from polars 1.28)"). Maintainers confirmed it is jemalloc
arena retention / fragmentation rather than a true leak — `orlp`: *"Even a very
small memory leak can be massively amplified by jemalloc"*; `ritchie46`: *"I
suspect fragmentation"*. It was closed by PR #27797 ("fix: Update to new
jemalloc"), which shipped in **py-1.41.2**.

The chunked reading works around the issue entirely, so the pipeline does not
need to depend on that upgrade. The conda environments still pin `polars=1.30.0`.

### Validation

`create_panel_versions.py`:

- Byte-identical output on all six files vs the old `read_csv_batched`
  implementation, on the real 705,421-row panel.
- 14 GB file completes under an 8 GB `ulimit -v` cap: 369 MB peak, 3.5 min,
  `all` = 224,000,001 rows.
- Edge cases: header-only input → six empty files with headers; missing
  `IMPACT` column → clean error.

`create_consensus_panel.py`:

- `consensus.all.tsv` byte-identical to the pre-change baseline (543,402 rows).
- `failing_consensus.all.tsv` byte-identical to the original test artifact.
- `.tsv.gz` depths input handled transparently (the real depths file is gzipped).
- 692 MB synthetic panel under a 1 GB `ulimit -v`: completes at 302 MB peak.
  The old implementation OOMs on the same input under the same cap.
- Old vs new peak RSS on that input: 1,652 MB → 305 MB (5.4×).

## 2. The `failing_consensus` accumulation bug

While validating the consensus rewrite, `failing_consensus.{version}.tsv` was
found to report counts far lower than the true per-sample failure counts.

Cause: the running totals were updated with

```python
failing_counts.update(failing_batch)
```

`dict.update` **overwrites** the existing values with the current chunk's
counts instead of adding to them, so only the last chunk's failures survived.
When that last chunk happened to have no failures, the file was not written at
all — which is why the old implementation silently produced no
`failing_consensus` file on the test data.

Fixed by accumulating explicitly:

```python
for sample, count in failing_batch.items():
    failing_counts[sample] += count
```

The counts now match an independent recomputation from the final consensus
output and the depths table.

## 3. Chromosome filtering: where it lives and why

Chromosome filtering used to be spread across several steps, with each step
applying its own subset of the rules. It is now consolidated:

| Rule | Where it is applied |
|---|---|
| Canonical chromosomes only (`chr1`–`chr22`, `chrX`, `chrY`, `chrM`) | `create_panel_versions.py` (panel side), `COMPUTEDEPTHS` and `FILTERDEPTHS` (depths side) |
| `chr` prefix normalisation | `COMPUTEDEPTHS` and `FILTERDEPTHS` |
| chrM removal (`--remove_chrM`) | `create_panel_versions.py` via `CREATECAPTUREDPANELS`, and the depths steps |

Decisions taken:

- **`create_consensus_panel.py` no longer filters chromosomes.** It consumes
  inputs that are already filtered, so the filtering was redundant. Removing it
  also keeps the merge logic simpler.
- **`FILTERDEPTHS` mirrors the `COMPUTEDEPTHS` chain and runs unconditionally.**
  Previously it only ran when `use_custom_minimum_depth > 0`, which meant a
  custom depths table could reach the consensus panel with un-normalised
  chromosome names and non-canonical contigs — breaking the merge. The
  `canonical_only` and `remove_chrM` filters are now applied there too, so a
  custom depths table has the same shape as a computed one.
- **`remove_chrM` is forwarded to `CREATECAPTUREDPANELS`.** The flag was
  accepted by `create_panel_versions.py` but never passed through from the
  module, so it had no effect on the captured panel.

### Groovy quoting note

The awk filters are embedded in Groovy strings. `$1` passes through literally,
but `\$1` renders to a literal backslash-dollar, which breaks awk inside single
quotes. The filters therefore use `\$1` in the Groovy source only where the
resulting shell command needs a literal `$1`.

Also note that `0` is falsy in Groovy, so
`task.ext.minimum_depth ? "| awk ..." : ""` correctly skips the filter when the
minimum depth is `0`.

## 4. Natural chromosome ordering in the consensus merge

The consensus merge compares positions from two independently sorted streams to
decide where to cut. That comparison used string ordering, where `chr10` sorts
before `chr9`. When the two files skipped different chromosomes the cutoff fell
on the wrong side of the lagging tail and the loop stalled.

Both the cutoff computation (`_pos_key`) and the within-batch sort
(`_chrom_rank_expr`) now use a natural rank: `chr1`..`chr22` → 1..22, `chrX` →
23, `chrY` → 24, `chrM`/`chrMT` → 25, anything unrecognised → 1000.

`_chrom_rank_expr` is a pure Polars expression rather than a lookup table, so it
adds no memory overhead. (Precomputing the map by scanning the inputs would load
the whole `CHROM` column — ~120 MB on a typical panel — just to produce a
handful of distinct names.)

Note: the `consensus.all.original.tsv` artifact in the test data predates this
change and is lexicographically sorted. It differs from current output in
ordering only; the content is identical when both are sorted.
