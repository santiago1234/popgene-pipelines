# Example data

Make pop file.

```bash
popinfo='/data/data_vault/smedina/data/genome-asia/2412-GenomeAsiaFreeze3/popinfo2.csv'
related_samples=/data/data_vault/smedina/data/genome-asia/2412-GenomeAsiaFreeze3/related-samples.txt
echo 'sample  pop' >popfile.txt
grep ',Maya,' "$popinfo" | grep -vFf "$related_samples"|cut -f1,4 -d, |tr ',' ' '>>popfile.txt
```
