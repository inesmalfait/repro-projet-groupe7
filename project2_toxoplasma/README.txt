## Run-to-condition mapping

The paper does not provide the SRR → sample mapping. We reconstructed it by
cross-referencing the SRA Run Selector metadata (PRJNA483261) with Table 1 of
the paper:

- "test group" → infected (T)
- "control group" → control (C)
- "X day post-infection" → timepoint 11 or 33
- "biological replicate N" → last digit of the paper sample code

See `config/samples.tsv` for the resulting table.
