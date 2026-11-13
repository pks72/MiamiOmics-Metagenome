# Running on different platforms

The same pipeline, software versions and parameters run on every platform; only the `-profile` changes.

| Platform | Scheduler | Containers | Command |
|---|---|---|---|
| University of Miami Pegasus | IBM LSF | Apptainer | `nextflow run . -profile pegasus --lsf_project <project> ...` |
| PSC Bridges-2 (NSF ACCESS) | Slurm | Singularity | `nextflow run . -profile bridges2 --slurm_account <allocation> ...` |
| Indiana Jetstream2 (NSF ACCESS) | none (cloud VM) | Docker | `nextflow run . -profile jetstream2 --max_cpus 32 --max_memory 120.GB ...` |
| Linux / macOS workstation | none | Docker | `nextflow run . -profile docker ...` |
| Any HPC with Singularity | site default | Singularity | `nextflow run . -profile singularity ...` |
| Workstation, tools on PATH | none | none | `nextflow run . -profile local ...` |

Run the built-in test first on any new platform:

```bash
nextflow run . -profile test,docker        # or test,pegasus / test,bridges2 / test,jetstream2
```

Requirements: Nextflow >= 24.04 and Java 17+. Resource defaults are in `conf/base.config`; override them with `-c my_resources.config`.

## Pipeline-specific notes

- Databases are large: keep them on shared project storage and pass folders (not tarballs) so they are not unpacked in every run, e.g. `--kraken2_db /path/to/k2_standard --host_index /path/to/host_bowtie2`.
- Kraken2 loads its database into memory. `KRAKEN2` uses the `process_high` label (12 CPUs, 72 GB); for the full standard database (~80 GB) raise it with `-c`, e.g. `process { withName: KRAKEN2 { memory = 100.GB } }`, or add `--kraken2_args '--memory-mapping'` on a fast file system.
- On Pegasus and Bridges-2 the BioContainers images are pulled as Apptainer/Singularity images into the cache folder; set `NXF_APPTAINER_CACHEDIR` / `NXF_SINGULARITY_CACHEDIR` to a shared location to reuse them.
- To run nf-core/taxprofiler or nf-core/mag with these platform settings, see [nf-core-taxprofiler.md](nf-core-taxprofiler.md).
