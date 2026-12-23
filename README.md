# mimosa

Reference selection for viral (meta)genome assembly.

mimosa aligns assembled contigs to a set of candidate references with minimap2, then selects the smallest set of references that covers the contigs. When several sets are equally small, it picks the one with the highest total reference coverage.

## Install

Requires Python 3.11 or later and [minimap2](https://github.com/lh3/minimap2) on your `PATH`.

```bash
conda install -c bioconda minimap2
pip install git+https://github.com/DOH-JDJ0303/mimosa
```

Or build the container from the repository root:

```bash
docker build -t mimosa:1.0.0 .
```

## Usage

```bash
mimosa refs.jsonl.gz contigs.fa --outdir results --prefix sample1
```

You can give more than one reference file. The contig file always comes last.

| Option | Default | Description |
|---|---|---|
| `--min-query-cov` | 0.10 | Minimum contig coverage for an alignment to be considered |
| `--min-ref-cov` | 0.50 | Minimum reference coverage for a reference to be selected |
| `--include` | | Comma-separated references to include (`name=value` or `key=value`) |
| `--exclude` | | Comma-separated references to exclude (`name=value` or `key=value`) |
| `--outdir` | `.` | Output directory |
| `--prefix` | `selected` | Base name for the selected reference files |
| `--keep-work` | off | Keep intermediate files in `<outdir>/work` |
| `--validate` | off | Validate the references, then exit |

## References

References can be FASTA, JSONL, or a mix, optionally gzipped. A JSONL file has one record per line:

```json
{"sequence": "ACGT...", "metadata": {"taxon": "Influenza A", "species": "Influenza A virus", "segment": "4", "variant": "H3"}}
```

FASTA references are named by the first word of the header. JSONL references are named by the first rule that applies:

1. `name`
2. `taxon`, `segment` and `variant`, if all are present (`Influenza_A-4-H3`)
3. `basename`
4. Whichever of `taxon`, `segment` and `variant` are present (`SARS-CoV-2-XBB.1.5`)
5. `Reference`

Duplicate names get a numeric suffix.

## Outputs

| File | Contents |
|---|---|
| `<prefix>.fa.gz` | Selected reference sequences |
| `<prefix>.jsonl.gz` | Selected reference records |
| `coverage-summary.csv` | Share of input nucleotides covered, by taxon and species |
| `reference-summary.csv` | Number of selected references by taxon or species, and segment |

If no reference meets the criteria, mimosa still exits successfully and writes only the two summary files.

## Nextflow

`mimosa.nf` contains a ready-made process. minimap2 uses every CPU that Python reports, so the process sets `PYTHON_CPU_COUNT` to `task.cpus`. This needs Python 3.13 or later, which the container has.

## License

Apache License 2.0. See [LICENSE](LICENSE).
