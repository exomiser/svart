Changelog
=

2.0.0
==

- Simplified `CoordinateSystem` to just `ONE_BASED`
  and `ZERO_BASED`. ([issue #58](https://github.com/exomiser/svart/issues/58))
- Removed redundant `Position` class.
- Removed redundant `Bound` class. ([issue #60](https://github.com/exomiser/svart/issues/60))
- Moved `Position` and `Bound` semantics into `Coordinates` with new `Coordinates.of()`, `Coordinates.oneBased()`
  and `Coordinates.zeroBased()` static constructor methods
- Changed behaviour of `Coordinates.overlap` such that zero-length intervals are not considered as overlapping if they
  touch/abut another coordinate's boundaries. For example, an insertion directly 5' of a transcript start site will not
  be considered to overlap the start site.
- Variant, Breakend and BreakendVariant and their implementations have all had `Genomic` prepended to their names in
  order to try and minimise name clashes with uses in other
  libraries. ([issue #57](https://github.com/exomiser/svart/issues/57))
- Added `Transposable` and `Convertible` interfaces for use
  by `GenomicRegion`. ([issue #68](https://github.com/exomiser/svart/issues/68))
- Renamed `Region` to `Interval`
- Renamed `Interval.overlapsWith()` to `overlaps()`
- Added new `GenomicInterval` interface for all non-transposable, non-convertible genomic interval functionality
- Renamed `GenomicRegion.overlapsWith()` to `overlaps()`. This is now found on `GenomicInterval`.
- Added new `IntervalTree` and `GenomicIntervalIndex` utility classes for efficient searching of overlapping intervals.
- Updated `GenomicAssemblies` ergonomics for easier use by client
  code ([issue #66](https://github.com/exomiser/svart/issues/66))
- Added new `GenomicAssemblies.T2T_CHM13v2_0()` method for those wanting to use the latest Human T2T-CHM13v2.0 assembly.
- `GenomicVariant` is now a sealed interface with three kinds: `GenomicSequenceVariant`, `GenomicSymbolicVariant` and
  `GenomicBreakendVariant`. This allows an exhaustive `switch` over the kinds of variant. The `GenomicVariant.of` methods
  will create the correct kind for the sequence or symbolic alleles
  provided. ([issue #64](https://github.com/exomiser/svart/issues/64))
- Added new `GenomicVariantWrapper` interface for adding data to a `GenomicVariant`. This replaces extending
  `BaseVariant` or `BaseBreakendVariant`, which have been removed along with their builders.
- `GenomicBreakendVariant` is now a record and `GenomicBreakend` is a sealed interface. New instances of `GenomicBreakend`
  can be created using the `GenomicBreakend.of()` and `GenomicBreakend.unresolved()` methods.
- Breakend ALT alleles, e.g. `C[2:321682[` or `C.`, can only be represented by a `GenomicBreakendVariant`, created using
  `VcfConverter.convertBreakend()`. `GenomicVariant.of()` and `VcfConverter.convertSymbolic()` will throw an exception for
  these. The symbolic `<BND>` and `<TRA>` alleles are represented by a `GenomicSymbolicVariant`.
- `mateId` and `eventId` are only available from `GenomicBreakendVariant`. `Breakend.mateId()` has been removed. The
  `mateId` of a `GenomicBreakendVariant` is the `id` of its right breakend.
- Changed the coordinates of a `GenomicBreakend` on the negative strand so that they are located at the break. A
  negative strand left breakend (e.g. `]13:123456]T`) is now located before the VCF `POS` and a negative strand right
  breakend (e.g. `C]2:321681]`) after the mate position. Previously these were located one base to the other side of the
  `POS` or mate position, so the `start` and `end` of these breakends, and of a `GenomicBreakendVariant` with a negative
  strand left breakend, will differ by one base from earlier versions. Positive strand breakends are unchanged.
- Fixed single breakends (e.g. `C.` or `.C`) so that `GenomicBreakendVariant.alt()` no longer contains the `.` and
  `changeLength()` is no longer one base too long. Inserted sequence is now reverse-complemented for a negative strand
  single breakend (e.g. `.AGTC`) and is included by `VcfBreakendFormatter.makeAltVcfField()`.
- Malformed single breakends, such as those where the base next to the `.` does not match the `REF` (e.g. `REF` `C`,
  `ALT` `G.`) or containing other characters (e.g. `C..`), will now throw an exception.
- Mated breakends at a telomere using a `.` in place of the `REF` base (e.g. `.[13:123457[`) are now resolved with their
  mate, where previously they were treated as a single breakend. These are only accepted at the virtual telomeric
  positions 0 or contig length + 1 and are written in this form by `VcfBreakendFormatter.makeAltVcfField()`.
- Added new `GenomicBreakend.isTelomeric()` method to indicate that a breakend is located at, or beyond, either end of
  the contig.
- `VcfConverter.convertBreakend()` now uses the `BaseRetentionStrategy` of the converter's `VariantTrimmer`, as the
  other convert methods do. With `retainingCommonBase()` the `GenomicBreakendVariant` keeps the VCF `REF` base, as
  before. With `removingCommonBase()` the `ref` is empty and the `start` and `end` are the zero-length position of the
  break. `VcfBreakendFormatter` will use an `N` in place of an empty `ref`.
- Removed the `VcfConverter` methods which accept a builder.
- Deprecated `BaseGenomicRegion` for removal. Implement `GenomicRegion` or `GenomicInterval` instead.
- Added new `GenomicInterval.requireValid()` and `GenomicRegion.requireValid()` methods for validating the contig, strand
  and coordinates in classes implementing these interfaces.
- Used [SO:0001059](http://www.sequenceontology.org/browser/current_svn/term/SO:0001059) as a base for
  defining `VariantType`, in particular SNV, MNV, DEL, INS. ([issue #67](https://github.com/exomiser/svart/issues/67))
- Added new `VariantType.DELINS` for indicating a deletion+insertion
  event. ([issue #69](https://github.com/exomiser/svart/issues/69))
- Added new `VariantType.REPEAT` and `VariantType.CNV_TR` for indicating a tandem repeat event in VCF4.4. The base type of
  `CNV_TR` and `STR` is `REPEAT`.
- Changed the base type of `VariantType.TRA` to `BND` and that of `VariantType.SYMBOLIC` to `UNKNOWN`.
- Updated `VariantType.MNV` detection and added ability to detect `VariantType.INV`.
- Added new methods `startStd()`, `startZeroBased()`, `startZeroBased(strand)`, and their "end" and "oneBased"
  combinations to the `GenomicInterval` class for more concise client code.
- Removed the test for `id` equality from sequence and symbolic variants for comparison only based on sequence change
  identity.
- Added new `VcfBreakendFormatter` functions, `makePosVcfField()` and `makeRefVcfField()`, to allow easy conversion
  of `GenomicBreakendVariant` `start` and `ref` values back to their VCF representation.
- Added extensive documentation to various classes to explain their relationships and usage contexts.
- Added new `CompactSequenceVariant` and related [`VariantKey`](https://www.biorxiv.org/content/10.1101/473744v3) 
  implementation for compact representation of short sequence variants.
- Renamed `Seq` class to `NucleotideSeq`
- `VariantTrimmer` is now a final class with a `BaseRetentionStrategy` enum. Use the `leftShiftingTrimmer()` and
  `rightShiftingTrimmer()` methods to get an instance.
- Added new `VariantTrimmer.trimVariant()` methods for trimming a `GenomicVariant`, or one of its kinds. With
  `removingCommonBase()` the padding `ref` base of a `GenomicSymbolicVariant` or `GenomicBreakendVariant` is removed, so a
  `GenomicBreakendVariant` created with `VcfBreakendResolver` can be trimmed this way.
- Minor re-organisation of packages to better represent the classes and concepts of the library. e.g. `util` package has
  been split into new `sequence` and `vcf` packages.
- Updated Java requirement to 21