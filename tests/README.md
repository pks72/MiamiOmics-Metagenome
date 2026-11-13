# Tests

## Test data

No data are stored in this repository except `tests/data/` (32 KB).

| Profile | Data | Source |
|---|---|---|
| `test` | 4 public Illumina runs (ERR5766176, ERR5766176_B, ERR5766180, ERR5766181), a tiny Kraken2/Bracken database (*S. cerevisiae* + human genomes) and the SARS-CoV-2 reference used as a stand-in host genome | downloaded at run time from [nf-core/test-datasets](https://github.com/nf-core/test-datasets) (`taxprofiler` and `modules` branches), ~450 MB |
| `test_profiles` | `tests/data/*.report.txt`: Kraken2 and Bracken reports produced by running the `test` profile on the reads above; `tests/data/profiles.csv` lists them | this repository |

`assets/test_metadata.tsv` assigns the four runs to two **synthetic** groups (A/B) and batches; it exists only to exercise the statistics code. With a two-genome database the test results are biologically meaningless (two taxa); the tests check that every step runs and writes the expected files. ERR5766176_B is a copy of ERR5766176 in nf-core/test-datasets, so those two samples have identical profiles.

## Running the tests

```bash
# workflow
nextflow run . -profile test -stub-run            # structure only, no tools needed
nextflow run . -profile test,docker               # end to end
nextflow run . -profile test_profiles,docker      # downstream only, no downloads

# unit tests of bin/ helpers
python3 -m unittest discover -s tests/python -v
Rscript -e 'testthat::test_dir("tests/testthat")'
```

The unit tests build their own small synthetic inputs in temporary folders.
