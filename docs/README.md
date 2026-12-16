# bbglab/deepCSA: Documentation

The bbglab/deepCSA documentation is split into the following pages:

- [Usage](usage.md)
  - An overview of how the pipeline works and how to run it.
- [Input scenarios](input_scenarios.md)
  - The three supported input modes (VCF + BAM, VCF + precomputed depths, cohort MAF + precomputed depths) and when to use each.
- [File formatting](file_formatting.md)
  - An overview of the specific formats required for each of the custom mandatory or optional files.
- [Output](output.md)
  - An overview of the different results produced by the pipeline and how to interpret them.
- [Computed metrics and how to interpret them](metrics.md)
  - What each analysis computes, the meaning of its columns, and a question-by-question guide to reading the results.
- [Tools](tools.md)
  - An overview of the explanation of the tools used in deepCSA and the rationale behind some of the decisions or computations.
- [Test data](test_data.md)
  - Where the test data lives, what it contains, and how it is consumed by the nf-test suite.
- [Issue resolution](issue_resolution.md)
  - Known issues encountered during development and how they were resolved.
- [Panel building: memory and chromosome filtering](panel_memory.md)
  - Why the panel scripts read their inputs in chunks instead of using
    `polars.read_csv_batched`, the measurements behind that decision, and where
    chromosome filtering is applied.
