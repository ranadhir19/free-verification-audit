#!/bin/bash
cd "$(dirname "$0")"
TARGET=286873029
URL=https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_36/chembl_36_chemreps.txt.gz
for i in $(seq 1 300); do
  sz=$(stat -c '%s' chembl_36_chemreps.txt.gz 2>/dev/null || echo 0)
  if [ "$sz" -ge "$TARGET" ]; then echo "COMPLETE size=$sz after $((i-1)) resumes"; break; fi
  echo "attempt $i: size=$sz $(date -u +%H:%M:%S)"
  curl -sS -C - -o chembl_36_chemreps.txt.gz "$URL" 2>&1 | tail -1
  sleep 2
done
ls -la chembl_36_chemreps.txt.gz
sha256sum chembl_36_chemreps.txt.gz
