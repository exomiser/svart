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
- `GenomicVariant` is now a sealed interface with five kinds: `GenomicSequenceVariant`, `GenomicSymbolicVariant`,
  `GenomicBreakendVariant`, `GenomicRepeatVariant` and `GenomicCopyNumberVariant`. This allows an exhaustive `switch` over the kinds of variant. The
  `GenomicVariant.of` methods will create the correct kind for the sequence or symbolic alleles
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
- Added new `GenomicRepeatVariant` for tandem repeat alleles, such as short tandem repeat (STR) expansions. The allele is
  described by a `RepeatAllele` of one or more `RepeatSequence`, each being a repeat unit and the number of times it is
  repeated e.g. `(CAG)5(CA)1(CAG)4`. The `RepeatAllele` provides the length, range of lengths and sequence of the whole
  allele. The variant describes the whole repeat tract in the reference, either with a symbolic `alt` such as
  `<CNV:TR>` or, where the sequence is known, with the sequences of the reference repeat tract and the whole allele as
  the `ref` and `alt`. The `changeLength()` is calculated from the repeat sequences and is not the VCF `SVLEN`, which for
  a `<CNV:TR>` allele is the length of the repeat in the reference.
- Added new `CountConfidenceInterval` for the confidence interval around the unit count of a `RepeatSequence`. Unlike a
  `ConfidenceInterval` around a position this can have an unknown upper bound, for repeats known to have _at least_ a
  number of units. `GenomicRepeatVariant` has new `minChangeLength()` and `maxChangeLength()` methods for the range of
  an imprecise allele and its `isPrecise()` requires both the coordinates and the unit counts to be precise.
- Added new `VcfConverter.convertRepeat()` methods for creating a `GenomicRepeatVariant` from a VCF record.
- Added new `VcfRepeatParser` for reading the repeat sequences of a tandem repeat allele from a VCF record. This
  supports the `<CNV:TR>` allele and `RN`, `RUS`, `RUL`, `RUC`, `RB`, `CIRUC` and `CIRB` fields of VCF 4.4 and 4.5, and
  the `<STRn>` allele and `RU`, `REPCN` and `REPCI` fields written by ExpansionHunter and DRAGEN.
- Tandem repeat alleles, e.g. `<CNV:TR>` or `<STR12>`, can only be represented by a `GenomicRepeatVariant`.
  `GenomicVariant.of()`, `GenomicSymbolicVariant.of()` and `VcfConverter.convertSymbolic()` will throw an exception for
  these.
- Added new `GenomicCopyNumberVariant` for copy number alleles, such as `<CNV>`, following the copy number section of
  VCF 4.4 and 4.5. This holds the `AlleleCopyNumber` of the allele (the VCF `INFO` `CN`), where the reference carries a
  single copy of the segment. Where this is not known the copy number is `AlleleCopyNumber.unknown()`, unless stated by
  the alt allele e.g. `<CN0>`, `<CNV:LOSS>` or `<CNV:GAIN>`. The new `copyNumberChange()` method returns a
  `CopyNumberChange` of `LOSS`, `NEUTRAL`, `GAIN` or `UNKNOWN`. The
  `changeLength()` is `(copyNumber - 1) * segmentLength()`, or 0 when the copy number is not known, with
  `minChangeLength()` and `maxChangeLength()` giving the range. The total copy number of a sample (the VCF `FORMAT` `CN`)
  is not part of the variant.
- `<DEL>` and `<DUP>` alleles can now be either a `GenomicCopyNumberVariant` or a `GenomicSymbolicVariant`, and the kind
  records their meaning, which was ambiguous before VCF 4.4. VCF 4.4 and 4.5 state that "`<DEL>` and `<DUP>` copy number
  (SVCLAIM=D) alleles should be treated as `<CNV>` alleles that implicitly define INFO CN=0 and CN=2, respectively":
  - A `GenomicCopyNumberVariant` with a `<DEL>` or `<DUP>` alt allele is a change in the abundance of the segment, an
    `SVCLAIM` of `D`. `GenomicCopyNumberVariant.of()` accepts these without a copy number, giving a `<DEL>` a copy number
    of 0 and a `<DUP>` a copy number of 2, as it gives `<CNn>` a copy number of n, `<CNV:LOSS>` 0 and `<CNV:GAIN>` at
    least 2. A given copy number must agree with the allele, a `LOSS` for a `<DEL>` and a `GAIN` for a `<DUP>`,
    otherwise an exception is thrown. The alt allele is kept, so the record can be written as it was read.
  - A `GenomicSymbolicVariant` with a `<DEL>` or `<DUP>` alt allele is a breakpoint, a deletion or tandem duplication of
    the sequence, an `SVCLAIM` of `J` or `DJ`. `GenomicVariant.of()`, `GenomicSymbolicVariant.of()` and
    `VcfConverter.convertSymbolic()` still create these for any `<DEL>` or `<DUP>`.
  - `VcfConverter.convertAllele()` reads the `SVCLAIM` of each alt allele, returning a `GenomicCopyNumberVariant` for an
    `SVCLAIM` of `D` and a `GenomicSymbolicVariant` otherwise, including where there is no `SVCLAIM`. Records written
    before VCF 4.4, such as the `<DEL>` and `<DUP>` copy number calls of GATK gCNV or DRAGEN, therefore remain a
    `GenomicSymbolicVariant`. Both kinds have the same coordinates and `changeLength()`.
- Added new `AlleleCopyNumber` holding the number of copies of a segment carried by an allele, with a
  `CountConfidenceInterval` (the VCF `CICN`). This gives the `min()` and `max()` copy numbers, whether it `isKnown()` and
  `isPrecise()`, and its `change()` as a `CopyNumberChange`. `AlleleCopyNumber.ofEstimate()` reads a fractional copy
  number, such as the VCF 4.4 `INFO` `CN` of 2.6, as the nearest whole number with a confidence interval covering it.
- Added new `VcfConverter.convertCopyNumber()` methods for creating a `GenomicCopyNumberVariant` from a VCF record.
- Added new `VcfConverter.convertAllele()` methods for converting any `ALT` allele of a VCF record. These choose the kind
  of `GenomicVariant` from the allele and read the values it needs from the `INFO` fields, as defined from VCF 4.4 while
  accepting earlier versions. These return an empty `Optional` for alleles which do not describe a variant, e.g. `*` or
  `<NON_REF>`. The `INFO` fields are provided by a function, e.g. from an HTSJDK `VariantContext`, or by the map
  returned from the new `VcfConverter.parseInfo()` for an unparsed `INFO` column. A further method takes the `ALT` and
  `INFO` columns as text, for the simple case of a record with a single `ALT` allele.
- `CIPOS`, `CIEND`, `CILEN` and `CICN` are read as a pair of values for each `ALT` allele (VCF 4.4), or a single pair for
  the record (VCF 4.2). Following VCF 4.4 and 4.5, "If CIEND is missing, it is assumed to match CIPOS", so a symbolic
  allele without a `CIEND` has the confidence interval of its `POS` at its end, rather than a precise end. A `CIEND` of
  `0,0` is a precise end. As the end of a symbolic allele is inferred from its `SVLEN`, a missing `CIEND` is also widened
  by the `CILEN` of the allele, other than for an `<INS>`, where `CILEN` is the confidence interval of the length of the
  inserted sequence. The `CIEND` of a breakend is the confidence interval of its mate, which is given in the mate's own
  record, so this is not assumed to match the `CIPOS`.
- Added `VcfSpecificationTest`, testing `VcfConverter.convertAllele()` against the text and examples of each section of
  the VCF 4.5 specification, and those of VCF 4.4 and 4.2 where these differ.
- `CNV` alleles, e.g. `<CNV>`, `<CNV:GAIN>` or `<CN0>`, can only be represented by a `GenomicCopyNumberVariant`.
  `GenomicVariant.of()`, `GenomicSymbolicVariant.of()` and `VcfConverter.convertSymbolic()` will throw an exception for
  these. `<DEL>` and `<DUP>` can be either kind, as described above.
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
- Added new `VariantType.CN` for the `<CN0>`, `<CN1>`... copy number alleles used by the 1000 Genomes project. The base
  type of `CN` is `CNV`.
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
  `removingCommonBase()` the padding `ref` base of a `GenomicSymbolicVariant`, `GenomicBreakendVariant`,
  `GenomicCopyNumberVariant` or symbolic `GenomicRepeatVariant` is removed, so a `GenomicBreakendVariant` created with `VcfBreakendResolver` can be trimmed this
  way. A `GenomicRepeatVariant` with known `ref` and `alt` sequences is not trimmed.
- Minor re-organisation of packages to better represent the classes and concepts of the library. e.g. `util` package has
  been split into new `sequence` and `vcf` packages.
- Updated Java requirement to 21