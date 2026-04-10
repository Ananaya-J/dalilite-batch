#!/usr/bin/env python3
"""Post-process DaliLite CSV into Z-score pivot table."""
import argparse, csv, statistics
def main():
    p = argparse.ArgumentParser()
    p.add_argument("--csv", required=True)
    p.add_argument("--out_pivot", default=None)
    args = p.parse_args()
    with open(args.csv) as f: rows = list(csv.DictReader(f))
    queries = sorted(set(r['query_file'] for r in rows))
    targets = sorted(set(r['target_file'] for r in rows))
    pivot = {(r['query_file'],r['target_file']): r.get('z_score','NA') for r in rows}
    if args.out_pivot:
        with open(args.out_pivot,'w',newline='') as f:
            w = csv.writer(f)
            w.writerow(['query']+targets)
            for q in queries: w.writerow([q]+[pivot.get((q,t),'NA') for t in targets])
    for q in queries:
        zs = [float(pivot[(q,t)]) for t in targets if pivot.get((q,t),'NA')!='NA']
        if zs: print(f"{q[-20:]:>25} mean={statistics.mean(zs):.1f} max={max(zs):.1f}")
if __name__ == "__main__": main()
