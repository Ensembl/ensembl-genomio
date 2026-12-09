# Usage

Import the library as usual:

```python
import ensembl.io.genomio
```

## CLI reference

The following commands are installed as entry points to ease integrating common tasks into your workflow:

<!-- entrypoints-table:start -->
| Command                          | Python target                                                 |
| -------------------------------- | ------------------------------------------------------------- |
| `annotation_update_description`  | `ensembl.io.genomio.annotation.update_description:main`       |
| `assembly_download`              | `ensembl.io.genomio.assembly.download:main`                   |
| `assembly_tracker`               | `ensembl.io.genomio.assembly.status:main`                     |
| `create_provider_ftp_yaml`       | `ensembl.io.genomio.metadata:main`                            |
| `database_factory`               | `ensembl.io.genomio.database.factory:main`                    |
| `events_dump`                    | `ensembl.io.genomio.events.dump:main`                         |
| `events_format`                  | `ensembl.io.genomio.events.format:main`                       |
| `events_load`                    | `ensembl.io.genomio.events.load:main`                         |
| `fasta_chunk`                    | `ensembl.io.genomio.fasta.chunk:main`                         |
| `fasta_compare`                  | `ensembl.io.genomio.fasta.compare:main`                       |
| `fasta_process`                  | `ensembl.io.genomio.fasta.process:main`                       |
| `fasta_recombine`                | `ensembl.io.genomio.fasta.recombine:main`                     |
| `fasta_split`                    | `ensembl.io.genomio.fasta.split:main`                         |
| `fasta_stats`                    | `ensembl.io.genomio.fasta.stats:main`                         |
| `features_combine_json`          | `ensembl.io.genomio.features.combine_json:main`               |
| `features_convert_to_genomio_json` | `ensembl.io.genomio.features.convert_to_genomio_json.base:main` |
| `features_core_load`             | `ensembl.io.genomio.features.load.core_load:main`             |
| `genbank_download`               | `ensembl.io.genomio.genbank.download:main`                    |
| `genbank_extract_data`           | `ensembl.io.genomio.genbank.extract_data:main`                |
| `genome_metadata_dump`           | `ensembl.io.genomio.genome_metadata.dump:main`                |
| `genome_metadata_extend`         | `ensembl.io.genomio.genome_metadata.extend:main`              |
| `genome_metadata_prepare`        | `ensembl.io.genomio.genome_metadata.prepare:main`             |
| `genome_stats_compare`           | `ensembl.io.genomio.genome_stats.compare:main`                |
| `genome_stats_dump`              | `ensembl.io.genomio.genome_stats.dump:main`                   |
| `gff3_overlaps`                  | `ensembl.io.genomio.gff3.overlaps:main`                       |
| `gff3_process`                   | `ensembl.io.genomio.gff3.process:main`                        |
| `manifest_check_integrity`       | `ensembl.io.genomio.manifest.check_integrity:main`            |
| `manifest_compute_stats`         | `ensembl.io.genomio.manifest.compute_stats:main`              |
| `manifest_generate`              | `ensembl.io.genomio.manifest.generate:main`                   |
| `query_db_meta`                  | `ensembl.io.genomio.database.meta_getter:main`                |
| `schemas_json_factory`           | `ensembl.io.genomio.schemas.json.factory:main`                |
| `schemas_json_validate`          | `ensembl.io.genomio.schemas.json.validate:main`               |
| `seq_region_dump`                | `ensembl.io.genomio.seq_region.dump:main`                     |
| `seq_region_prepare`             | `ensembl.io.genomio.seq_region.prepare:main`                  |
<!-- entrypoints-table:end -->

All scripts support `--help` for usage details and `--version` to return the library's version.
