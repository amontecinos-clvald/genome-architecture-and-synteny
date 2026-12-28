# Genome architecture and synteny

Synthetic 120 kb reference and query with planted 320 bp insertion, 400 bp deletion and 20 kb inversion. minimap2 PAF and CIGAR support a synteny dotplot and structural edit candidates. The simple parser is not a production SV caller. A separate four-contig contact-count toy model tests adjacency/order up to reversal, not Hi-C/Pore-C read processing, orientation or scaffolding software.

## Reproduce
```bash
python3 scripts/retry_benchmark.py --self-test
python3 scripts/retry_benchmark.py --project P12 --env-root /path/to/conda/envs --out run --threads 4
```

All sequences are generated independently at runtime; no unpublished biological data are distributed. See the observed integration status below.


The retry remaps query intervals left unaligned by the original whole-assembly alignment; reverse-strand candidates must meet coverage, identity and mapping-quality criteria. This is a controlled synthetic benchmark.

## Observed integration status

| Stage | Status | Scope |
|---|---|---|
| contact_graph | PASS | Toy contact-order test; not Hi-C/Pore-C |
| minimap2 | PASS | 2 original alignment records; 1 supplementary reverse gap alignments |
| structural_edits | PASS | 3/3 planted edits recovered; not a general SV caller |
| Hi-C/Pore-C | PENDING | No contact-read library or external scaffolder tested |

![contact_counts](figures/contact_counts.svg)

![sv_recovery](figures/sv_recovery.svg)

![synteny](figures/synteny.svg)

