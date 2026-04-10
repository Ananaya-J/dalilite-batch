# DaliLite Batch Parallel

Parallelized pairwise structural alignment using DaliLite v5. Handles DaliLite's constraints (4-character ID limit, temp file collisions) for batch processing of hundreds of structure pairs.

## What it does

1. **Imports** all query and target PDBs into DaliLite DAT format
2. **Distributes** all query × target pairs across N parallel workers
3. **Isolates** each worker in its own temp directory (avoids `fort.*` / `dccp` collisions)
4. **Parses** Z-scores, RMSD, aligned length, %identity into a CSV

## Installation

```bash
sudo apt install gfortran build-essential
wget http://ekhidna2.biocenter.helsinki.fi/dali/DaliLite.v5.tar.gz
tar xzf DaliLite.v5.tar.gz
cd DaliLite.v5/bin && make clean && make parallel
```

## Usage

```bash
# Edit paths at top of script, then:
bash batch_dali_parallel.sh 4    # 4 parallel workers
```

### Expected directory structure

```
work_dir/
├── queries/     # PDB files to align
├── targets/     # Reference PDB files
└── DAT/         # Created by import.pl
```

## DaliLite Constraints Solved

| Constraint | Problem | Solution |
|---|---|---|
| 4-char ID limit | `--pdbid` must be exactly 4 characters | Last 4 chars of filename for queries; manual mapping in `target_ids.yaml` for targets |
| Temp file collisions | `fort.*`, `*.dccp` written to CWD | Each worker gets isolated `tmp_worker_N/` directory |
| Import requirement | PDBs must be converted to DAT format first | `import.pl` pre-converts all structures |
| Path handling | Relative paths fail silently | Always use absolute paths |
| CSV thread safety | Parallel workers writing to same file | `flock` serializes CSV writes |

## Z-score Interpretation

| Z-score | Meaning |
|---|---|
| < 2 | Random noise |
| 8–15 | Same superfamily |
| 15–25 | Same family |
| 25–40 | Very close structural match |
| 40+ | Near-identical fold |

## Post-processing

```bash
# Generate Z-score pivot table (query × target matrix)
python parse_dali_results.py --csv dali_results.csv --out_pivot z_matrix.csv
```

## References

Holm L (2022) Dali server: structural unification of protein families. *Nucleic Acids Res* 50:W545–W552.
