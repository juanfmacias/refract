# refract

refract is a C++ port of `paftools.js liftover` which I wrote to speed up many small
liftovers.

It lifts BED intervals through a minimap2 PAF using the `cg:Z` cigar, either straight
from the PAF or from a prebuilt index when the same alignment gets reused.

## Build

```
make
```

Needs a C++20 compiler. There are no dependencies.

## Use

```
refract liftover -q 5 -l 50000 -d 1 aln.paf query.bed > lifted.bed
```

Flags follow paftools:

```
-m         merge BED intervals before lifting
-q INT     minimum mapping quality [5]
-l INT     minimum alignment length [50000]
-d FLOAT   maximum divergence, < 1 to enable [2]
```

Only primary and inversion alignments (`tp:A:P`, `tp:A:I`) are used, and those lines
must carry `cg:Z`. Lifted intervals are named `<query>_<start>_<end>`. If an interval
runs off the end of an alignment block, that end is clamped to the alignment bounds
and `_t5` or `_t3` is appended to the name.

## Index

Lifting many BED files against one alignment re-parses the same PAF every time, which
is usually the bulk of the runtime. Parse it once instead:

```
refract build-liftover-index aln.paf aln.rfx
refract liftover --index aln.rfx -q 5 -l 50000 -d 1 query.bed > lifted.bed
```

The index stores the parsed `cg:Z` segments. Output is identical either way, and the
tests check that.

## Test

```
make test
```

## Credit

The liftover algorithm is Heng Li's, from `paftools.js` in
[minimap2](https://github.com/lh3/minimap2). This is a reimplementation in C++, not a
wrapper around it.

## License

MIT, same as minimap2. See [LICENSE](LICENSE).
