# bio

DNA for [BinX](https://github.com/binx-lang/compiler): FASTQ and FASTA files (plain or gzip, including the bgzip files sequencers write), reverse complements, GC content, quality scores and k-mers.

It's plain BinX on top of the standard library: no C code, the same overflow and bounds checks as your own code, and only the functions you call end up in your program.

```sh
binx add github.com/binx-packages/bio
```

```
import bio
import fs

fn main() {
  match count("reads.fastq.gz") {
    ok(n) -> print("{n} reads")
    err(e) -> print("error: {e.message}")
  }
}

fn count(path: String) -> Int! {
  let f = fs.open(path)?
  var n = 0
  while true {
    match bio.next_fastq(f)? {
      some(r) -> {
        n++
        print("{r.id()}: GC {(bio.gc_content(r.seq) * 100.0).fixed(1)}%, quality {bio.mean_quality(r.qual).fixed(1)}")
      }
      none -> break
    }
  }
  fs.close(f)?
  n
}
```

## What's in it

| | |
|---|---|
| `bio.Record` | `name`, `seq`, `qual` (empty for FASTA). `r.id()` is the name up to the first space. |
| `bio.next_fastq(file) -> Record?!` | The next read of a FASTQ file opened with `fs.open`, or `none` at the end. Memory stays the same for any file size. |
| `bio.read_fastq(path) -> List[Record]!` | Every read of a (small) FASTQ file. |
| `bio.read_fasta(path) -> List[Record]!` | Every sequence of a FASTA file, over any number of lines; `;` comments skipped. |
| `bio.reverse_complement(seq) -> String` | `ACCGN` → `NCGGT`. Keeps lowercase; anything but A, C, G, T becomes N. |
| `bio.gc_count(seq) -> Int` | How many bases are G or C. |
| `bio.gc_content(seq) -> Float` | G and C among the A, C, G and T bases (N doesn't count), from 0.0 to 1.0. |
| `bio.mean_quality(qual) -> Float` | The mean Phred quality of a Phred+33 quality line (`I` is 40). |
| `bio.base_code(byte) -> Int` | A 0, C 1, G 2, T 3 (either case), -1 for anything else. |
| `bio.kmers(seq, k) -> List[Int]!` | The 2-bit code of every k-mer without an N, for k from 1 to 31. A code is from 0 to 4^k - 1, so it can index a list of counts. |
| `bio.kmer_codes(seq, k) -> List[Int]` | The same, for a `k` you know is from 1 to 31, with no result to unwrap: for the innermost loop. |
| `bio.kmer_text(code, k) -> String` | The k-mer a code stands for: `kmer_text(6, 2)` is `CG`. |

Every problem in a file is an error that says what was wrong and in which read: `FASTQ read `read1` has 4 bases but 3 qualities`, `FASTQ read `read7` ends after its bases: the `+` line is missing`, `could not open "reads.fq": no such file or folder`. A damaged gzip file is an error too, never silently wrong data.

## Speed

`examples/fastq_stats.bx` computes reads, bases, GC content, mean quality and a count of every 11-base k-mer (4,194,304 of them). On one million 150-base reads (318 MB), on an M-series Mac:

| | Time |
|---|---|
| `examples/fastq_stats.bx`, with this package | 1.5 s |
| The same statistics in one hand-written BinX loop (`bench/bio` in the compiler's repository) | 1.15 s |
| Rust, hand-written: standard library / noodles | 1.24 s / 1.18 s |
| C, hand-written | 1.08 s |

The package version reads each sequence three times (GC, quality, k-mers) and makes a small list of k-mer codes per read, which is the price of separate functions. When one pass matters, write the loop with `s.byte(i)` and `bio.base_code`, as `bench/bio` does.

## Tests

```sh
binx test --coverage
```

Every function, and every error, is tested: 100% of `bio.bx` runs in the tests. The files they read are in `testdata/`.

## License

Apache License, Version 2.0: see [LICENSE](LICENSE) and [NOTICE](NOTICE).
