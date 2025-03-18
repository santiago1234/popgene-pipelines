# Pipeline to detect related samples using IBD

## Notes

- Suggesting by Brian Browning:

    ```
	I recommend excluding low frequency markers before detecting IBD segments
    in sequence data.  Otherwise genotype and phasing error will be so
    closely-spaced along the chromosome that it will be difficult to detect IBD
    segments. The MAF filtering should be applied after phasing. At a minimum, I
    would exclude variants with minor allele count < 20 for IBD segment detection,
    and you could use a higher MAC threshold.  Sharon has told me that she has run
    IBD segment detection analyses that exclude markers with MAF < 0.4 and still
    obtained good results.
    ```

## Installation

```bash
mkdir bin
mv bin
wget https://faculty.washington.edu/browning/hap-ibd.jar
mv hap-ibd.jar bin
```


