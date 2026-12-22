svart - (structural) variant tool
=
[![Java CI with Maven](https://github.com/exomiser/svart/workflows/Java%20CI%20with%20Maven/badge.svg)](https://github.com/exomiser/svart/actions/workflows/maven.yml)
![Maven Central Version](https://img.shields.io/maven-central/v/org.monarchinitiative.svart/svart)

Svart is a small library for representing genomic variants and regions. It attempts to solve several common issues:

- First-class genomic assemblies
- Coordinate system off-by-one errors
- Representation of VCF sequence, symbolic and breakend variants with a consistent API
- Different variant trimming strategies 

The library provides a consistent API for creating, manipulating and comparing variation of different types by providing
interfaces along with immutable default implementations which developers can utilise to gain maximum utility from a
minimum amount of code without having to address issues in bioinformatics which are a common source of duplicated code and
frequently errors.

The code is completely free of external dependencies and requires Java 21 or later.

Motivation
==
This is intended to be used as a standard library for various Monarch and Monarch-related projects involving genomic 
variation such as [Exomiser](https://github.com/exomiser/Exomiser/),
[LIRICAL](https://github.com/TheJacksonLaboratory/LIRICAL), [Squirls](https://github.com/TheJacksonLaboratory/Squirls),
[SvAnna](https://github.com/TheJacksonLaboratory/SvAnna), to name a few.

These projects are inter-dependent to some extent and all require some level of ability to represent and manipulate 
genomic variation.

Given their interdependency there is substantial copying/re-implementation in the code-bases of these projects of various 
core concepts surrounding genomic variation. This library aims to provide a common set of interfaces and implementations 
which can be used to fulfill their collective use-cases and so reduce code duplication, bugs, and GC pressure due to 
object conversion between common types.

Design
==
There is a (mostly) compositional hierarchy of data types:

Contig
-
`Contig` -[has_length]-> `int`

`Contig` -[has_identifier]-> `int`

`Contig` -[has_name]-> `String`

GenomicAssembly
-
 `GenomicAssembly` -[has_some]-> `Contig`

CoordinateSystem
-
 `ONE_BASED` or `ZERO_BASED`

Coordinates
-
 `Coordinates` -[has_a]-> `CoordinateSystem`

 `Coordinates` -[has_start]-> `int`

 `Coordinates` -[has_end]-> `int`

Interval
-
 `Interval` -[has_some]-> `Coordinates`

Strand
-
 `POSITIVE` or `NEGATIVE`

GenomicInterval
-
 `GenomicInterval` -[is_a]-> `Interval`

 `GenomicInterval` -[has_a]-> `Contig`

 `GenomicInterval` -[has_a]-> `Strand`

GenomicRegion
-
 `GenomicRegion` -[is_a]-> `GenomicInterval`

 `GenomicRegion` -[is]-> `Transposable`

 `GenomicRegion` -[is]-> `Convertible`

GenomicVariant
-
 `GenomicVariant` -[is_a]-> `GenomicRegion`

 `GenomicVariant` -[has_a]-> `VariantType`

`GenomicVariant` is a `sealed` interface, so a variant is always exactly one of these five kinds:

GenomicSequenceVariant
-
 `GenomicSequenceVariant` -[is_a]-> `GenomicVariant`

GenomicSymbolicVariant
-
 `GenomicSymbolicVariant` -[is_a]-> `GenomicVariant`

GenomicBreakendVariant
-
 `GenomicBreakendVariant` -[is_a]-> `GenomicVariant`

 `GenomicBreakendVariant` -[has_left]-> `GenomicBreakend`

 `GenomicBreakendVariant` -[has_right]-> `GenomicBreakend`

 `GenomicBreakend` -[is_a]-> `GenomicRegion`

GenomicRepeatVariant
-
 `GenomicRepeatVariant` -[is_a]-> `GenomicVariant`

 `GenomicRepeatVariant` -[has_a]-> `RepeatAllele`

 `RepeatAllele` -[has_many]-> `RepeatSequence`

 `RepeatSequence` -[has_a]-> `CountConfidenceInterval`

GenomicCopyNumberVariant
-
 `GenomicCopyNumberVariant` -[is_a]-> `GenomicVariant`

 `GenomicCopyNumberVariant` -[has_a]-> `AlleleCopyNumber`

 `AlleleCopyNumber` -[has_a]-> `CountConfidenceInterval`

GenomicVariantWrapper
-
 `GenomicVariantWrapper` -[is_a]-> `GenomicRegion`

 `GenomicVariantWrapper` -[has_a]-> `GenomicVariant`


With this model, it is possible to express variation, using zero or one-based coordinates on a strand of a chromosome, for a 
given genome assembly in any coordinate system and easily manipulate and compare them without having to worry about what
strand or which coordinate system another `GenomicRegion` uses. Svart will do all this for you eliminating off-by-one
errors and providing an extensible model to plug into your code, so you can focus on the task at hand. It will ensure a
region can be placed on a contig and will validate the input sequence to conform to VCF standards.

With the v2.0 API a new interface `GenomicInterval` has been added as the parent to `GenomicRegion`. The `GenomicInterval`
is not a generic type to ease implementation by other classes and in particular it omits the `Convertible` and `Transposable` traits
whilst implementing helper methods such as `overlaps(GenomicInterval other)` or `startOnStrandWithCoordinateSystem()`.
Consequently, for developers wondering which interface to implement, in general they should decide based on whether their
class will benefit from being `Convertible` or `Transposable`. Methods accepting a `GenomicX` should therefore prefer 
the `GenomicInterval` type for the widest utility.

Example
==

Modelling a gene as a region on a chromosome. Here we're using the gene [FGFR2](https://www.ensembl.org/Homo_sapiens/Gene/Summary?db=core;g=ENSG00000066468;r=10:121478332-121598458).

```
Chromosome 10 (CM000672.1): 123,237,848-123,353,481 reverse strand. (1-based, positive strand coordinates for the FGFR2 gene on GRCh37)
Chromosome 10 (CM000672.2): 121,478,332-121,598,458 reverse strand. (1-based, positive strand coordinates for the FGFR2 gene on GRCh38)
```
The code below shows how to create a `GenomicAssembly`, create a `GenomicRegion` to represent the region of chromosome
10 to which the longest transcript expressing the FGFR2 can be aligned. We then create a `GenomicVariant` object representing a
SNV and check to see if this is located within the gene. FGFR2 is located on the negative strand, whereas variants from 
VCF are reported on the positive strand, so at first sight it might not appear that the variant is contained within the
gene. 

```java
class SnpAndGeneTest {
    @Test
    public void checkGeneContainsVariant() {
        // Load the Human GRCh37.13 assembly from a NCBI assembly report
        GenomicAssembly b37 = GenomicAssembly.readAssembly(Path.of("src/test/resources/GCF_000001405.25_GRCh37.p13_assembly_report.txt"));
        // alternatively you can use svart to download one using the GenBank or RefSeq accession:
        //    GenomicAssembly grch37p13 = GenomicAssemblies.downloadAssembly("GCF_000001405.25");
        // or use a default assembly:
        //    GenomicAssembly grch37p13 = GenomicAssemblies.GRCh37p13();

        // FGFR2 gene is located on chromosome 10 (CM000672.1): 123,237,848-123_357_972 reverse strand. (1-based, positive strand coordinates)
        Contig chr10b37 = b37.contigByName("10");
        GenomicRegion fgfr2Gene = GenomicRegion.of(chr10b37, Strand.POSITIVE, CoordinateSystem.oneBased(), 123_237_848, 123_357_972);
        // 10	123256215	.	T	G  - a pathogenic missense variant (GRCh37 VCF coordinates - 1-based, positive strand)
        GenomicVariant snv = GenomicVariant.of(chr10b37, Strand.POSITIVE, CoordinateSystem.oneBased(), 123_256_215, "T", "G");
        // Because svart knows about coordinate systems and strands it is possible to...
        // keep the gene on the positive strand:
        // GenomicRegion{contig=10, strand=+, coordinateSystem=ONE_BASED, startPosition=123237848, endPosition=123357972}
        assertThat(fgfr2Gene.contains(snv), equalTo(true));
        // or use it on the negative strand:
        // GenomicRegion{contig=10, strand=-, coordinateSystem=ONE_BASED, startPosition=12176776, endPosition=12296900}
        assertThat(fgfr2Gene.toNegativeStrand().contains(snv), equalTo(true));
    }
}
```

In the above example the default implementations provided by the library were used. These are immutable classes which 
can be used compositionally.

Adding your own data
==
To define your own type of region, such as a gene or an exon, implement `GenomicInterval` or `GenomicRegion` directly. A
`record` is usually all that is needed. The `BaseGenomicRegion` class is deprecated and will be removed.

`GenomicVariant` is sealed, so it can't be implemented outside svart. To add data to a variant, hold one using the
`GenomicVariantWrapper` interface. This needs two methods: one returning the variant and one creating a new instance of
your type with a different variant.

```java
record AnnotatedVariant(GenomicVariant genomicVariant, String geneSymbol) implements GenomicVariantWrapper<AnnotatedVariant> {
    @Override
    public AnnotatedVariant withGenomicVariant(GenomicVariant genomicVariant) {
        return new AnnotatedVariant(genomicVariant, geneSymbol);
    }
}
```

The wrapper provides the variant's methods, such as `start()`, `ref()` and `variantType()`, and changing the strand or
coordinate system returns your own type with its data intact:

```java
AnnotatedVariant annotated = new AnnotatedVariant(snv, "FGFR2");
AnnotatedVariant onNegativeStrand = annotated.toNegativeStrand();
```

A wrapper is a `GenomicRegion`, so it can be compared with other regions, but it is not a `GenomicVariant`. Use
`genomicVariant()` to pass the variant to methods which require one.

Representing variants - VCF
==
Svart models variants in a similar manner to [VCF](https://samtools.github.io/hts-specs/VCFv4.3.pdf), however it 
attempts to provide a unified and consistent model using the `GenomicVariant` interface.
In VCF precise variants of known sequence (_sequence_ variants) described using CHR, ID, POS, REF, ALT and also the
_symbolic_ variants where the ALT field denotes the type in angle brackets e.g. `<INS>` for an
insertion along with a change length and end (the SVLEN and END fields in the INFO column). 

Svart represents these as `GenomicSequenceVariant` and `GenomicSymbolicVariant`. Both are a `GenomicRegion` so that all 
variants have a start and end (like BED), but also have a `VariantType` and a `changeLength`. For _sequence_ variants the end
and `changeLength` are derived from the REF and ALT alleles, whereas for _symbolic_ variants these need to be provided. The 
`GenomicVariant.of` static factory methods will create the correct kind of variant for the alleles provided, requiring users
to consider important, but often implicit values for the `Strand` and `CoordinateSystem` with which a variant is described.

As `GenomicVariant` is sealed, a `switch` can handle each kind of variant without needing a default case:

```java
String description = switch (variant) {
    case GenomicSequenceVariant seq -> seq.ref() + ">" + seq.alt();
    case GenomicSymbolicVariant sym -> sym.alt() + " changeLength=" + sym.changeLength();
    case GenomicBreakendVariant bnd -> bnd.left().contigName() + " joined to " + bnd.right().contigName();
    case GenomicRepeatVariant rep -> rep.repeatAllele() + " changeLength=" + rep.changeLength();
    case GenomicCopyNumberVariant cnv -> cnv.copyNumberChange() + " copyNumber=" + cnv.copyNumber();
};
```

_Sequence_ and _symbolic_ variants are always intra-chromosomal changes (i.e. on the same chromosome/contig) whereas
_breakend_ variants are somewhat anomalous as they describe the way one or two _different_ chromosomes are broken and 
re-arranged. These are handled by the `GenomicBreakendVariant` which is composed of a left and right `GenomicBreakend` derived from a
single VCF record (line). The full re-arrangement requires assembling the `GenomicBreakendVariant`s together by matching the
`mateId` of one with the `id` of another. The VCF representation of breakends is quite esoteric and relies on a pattern in the
`ALT` column of a record to indicate the strand, chromosome, location and orientation of a mate end relative to the `REF`
position of the record e.g. `C[ctg2:5[` indicates `ctg2` position `5` (fully-closed coordinates) on the positive strand
is to the right of the reference allele `C` also on the positive strand. 

Use `VcfConverter.convertBreakend` to parse these into `GenomicBreakendVariant` instances. This needs a `GenomicAssembly` to
find the contig of the mate, so `GenomicVariant.of` and `VcfConverter.convertSymbolic` will throw an exception if given a
breakend `ALT` allele. The `VcfBreakendFormatter` will convert a `GenomicBreakendVariant` back to its VCF `POS`, `REF` and
`ALT` values.

As with the other `VcfConverter` methods, the `VariantTrimmer` given to the converter controls what happens to the VCF
`REF` base, which for a breakend is a padding base. A trimmer `retainingCommonBase()` keeps it, so the original `REF` and
`ALT` can be written back. A trimmer `removingCommonBase()` gives a `GenomicBreakendVariant` with an empty `ref`, located
at the zero-length position of the break. The original `REF` base then cannot be recovered without a reference sequence,
so the `VcfBreakendFormatter` will use an `N` in its place.

The exceptions are the symbolic `<BND>` and `<TRA>` alleles. These don't describe the mate, so they are represented as a
`GenomicSymbolicVariant`. Note that `isBreakend()` returns `true` for these too, so check for a `GenomicBreakendVariant`
before using the `left()` and `right()` breakends.

_Tandem repeat_ variants, such as short tandem repeat (STR) expansions, are handled by the `GenomicRepeatVariant`. A
caller will often know how many times a repeat unit is repeated without knowing the sequence of the allele, or will only
know that there are _at least_ a certain number of units as the reads did not span the repeat. VCF 4.4 introduced the
`<CNV:TR>` allele for these, where the repeat is described in the `INFO` fields, and ExpansionHunter and DRAGEN write
a `<STRn>` allele where `n` is the number of repeat units. In svart the allele is a `RepeatAllele` of one or more
`RepeatSequence`, each being a repeat unit and the number of times it is repeated, so `(CAG)5(CA)1(CAG)4` has three of
these. The `RepeatAllele` gives the length and sequence of the whole allele, and its reverse complement. The unit count
of each `RepeatSequence` has a `CountConfidenceInterval`, which unlike the `ConfidenceInterval` of a position can have
an unknown upper bound.

A `GenomicRepeatVariant` always describes the _whole_ repeat tract, so its coordinates are those of the repeat in the
reference. Its `changeLength()` is the difference between the length of the allele and that of the reference repeat
tract, with `minChangeLength()` and `maxChangeLength()` giving the range where the unit count is imprecise. Note that
this is not the VCF `SVLEN`, which for a `<CNV:TR>` allele is the length of the repeat in the reference. There are two
forms:

- _symbolic_, where the sequence is not known and the `alt` is the symbolic allele e.g. `<CNV:TR>`. The length of the
  allele is taken from the repeat sequences.
- _resolved_, where the `ref` is the sequence of the reference repeat tract and the `alt` the sequence of the whole
  allele. These are not trimmed, as the bases remaining would be those of the insertion or deletion within the repeat,
  which is a `GenomicSequenceVariant`.

Use `VcfConverter.convertRepeat` to create these from a VCF record, with the `VcfRepeatParser` to read the repeat
sequences from the `INFO` fields of a `<CNV:TR>` (VCF 4.4 and 4.5) or `<STRn>` (ExpansionHunter and DRAGEN) record.
`GenomicVariant.of` and `VcfConverter.convertSymbolic` will throw an exception if given a tandem repeat `ALT` allele.

_Copy number_ variants, such as the `<CNV>` allele, are handled by the `GenomicCopyNumberVariant`. Following VCF 4.4 and
4.5, this holds the number of copies of a segment carried by the allele (the `INFO` `CN` field), where the reference
carries a single copy. A copy number of 0 is a loss of the segment, 1 is no change and 2 or more is a gain, which the
`copyNumberChange()` method returns as a `CopyNumberChange` of `LOSS`, `NEUTRAL`, `GAIN` or `UNKNOWN`, so that downstream
code can switch on the effect of the allele without needing to know how it was encoded:

```java
switch (cnv.copyNumberChange()) {
    case LOSS -> ...
    case NEUTRAL -> ...
    case GAIN -> ...
    case UNKNOWN -> ...
}
```

The `copyNumber()` is an `AlleleCopyNumber`, a `count()` with a `CountConfidenceInterval` (the `INFO` `CICN` field), so a
copy number known to be _at least_ 2 can be described. It gives the `min()` and `max()` copy numbers and the `change()`.
A fractional `INFO` `CN`, such as 2.6, is read with `AlleleCopyNumber.ofEstimate`, which rounds it to 3 with a
confidence interval of (-1, +0). Many callers only provide the total copy number of each sample (the `FORMAT` `CN`
field), in which case the copy number of the allele is `AlleleCopyNumber.unknown()`, unless this is stated by the `ALT`
allele itself e.g. `<CN0>`, `<CNV:LOSS>` or `<CNV:GAIN>`.
The total copy number of a sample depends on its genotype, so is not part of the variant. The `changeLength()` is the
number of bases gained or lost, `(copyNumber - 1) * segmentLength()`, so a `<CNV>` with a copy number of 0 has the same
`changeLength()` as a `<DEL>` of the same segment.

A `<DEL>` or `<DUP>` allele can describe either a change in the copy number of the segment or a breakpoint, a
deletion or tandem duplication of the sequence. VCF 4.4 and 4.5 use the `SVCLAIM` field to say which, stating that
"`<DEL>` and `<DUP>` copy number (SVCLAIM=D) alleles should be treated as `<CNV>` alleles that implicitly define INFO
CN=0 and CN=2, respectively", while an `SVCLAIM` of `J` or `DJ` claims a breakpoint. In svart the kind of variant
records the meaning, so it does not need the `SVCLAIM`:

| Kind                       | `<DEL>` or `<DUP>` is                         | VCF `SVCLAIM`   | copy number                          |
|----------------------------|-----------------------------------------------|-----------------|--------------------------------------|
| `GenomicCopyNumberVariant` | a change in the copy number of the segment    | `D`             | 0 for `<DEL>`, 2 for `<DUP>` if none given |
| `GenomicSymbolicVariant`   | a breakpoint, a deletion or tandem duplication | `J` or `DJ`     | n/a                                  |

Both keep the `<DEL>` or `<DUP>` `ALT` allele and have the same coordinates and `changeLength()`. A
`GenomicCopyNumberVariant` with a `<DEL>` must have a copy number which is a `LOSS`, and one with a `<DUP>` a `GAIN`, e.g.
3 copies. `VcfConverter.convertAllele` reads the `SVCLAIM` of each `ALT` allele, returning a `GenomicCopyNumberVariant`
for a `D` and a `GenomicSymbolicVariant` otherwise, including where there is no `SVCLAIM`. Records written before VCF 4.4,
such as the `<DEL>` and `<DUP>` copy number calls of GATK gCNV or DRAGEN, therefore remain a `GenomicSymbolicVariant`.

```java
// chrA	2	.	T	<DEL>	.	.	SVLEN=2;SVCLAIM=D	GT	0/1
GenomicCopyNumberVariant loss = (GenomicCopyNumberVariant) vcfConverter.convertAllele(chrA, "", 2, "T", "<DEL>", 0, "SVLEN=2;SVCLAIM=D").orElseThrow();
loss.copyNumber().count();  // 0
loss.copyNumberChange();    // LOSS
// chrA	2	.	T	<DEL>	.	.	SVLEN=2;SVCLAIM=DJ	GT	0/1
GenomicSymbolicVariant deletion = (GenomicSymbolicVariant) vcfConverter.convertAllele(chrA, "", 2, "T", "<DEL>", 0, "SVLEN=2;SVCLAIM=DJ").orElseThrow();
```

Use `VcfConverter.convertCopyNumber` to create these from a VCF record. `GenomicVariant.of` and
`VcfConverter.convertSymbolic` will throw an exception if given a `CNV` `ALT` allele, such as `<CNV>` or `<CN0>`, and
create a `GenomicSymbolicVariant` for a `<DEL>` or `<DUP>`.

While svart is heavily influenced by VCF it does not provide a parser for VCF as this is better handled by the HTSJDK,
however much of the terminology and data is very close, for example the `ConfidenceInterval` class is used in conjunction
with the `Coordinates` class to encapsulate the POS/CIPOS and END/CIEND fields from VCF. Svart does, however provide a
`VcfConverter` class which provides methods to easily convert VCF small, symbolic, breakend, tandem repeat and copy number records into svart `GenomicVariant`
instances from, for example an HTSJDK `VariantContext`. The `VcfConverter` needs to be provided with the correct
`GenomicAssembly` for the VCF file and a `VariantTrimmer` to allow the user to specify how they wish any multi-allelic
sites to be trimmed. For example, this is how the VCF fields for a SNV called against GRCh37 would be converted:

```java
class ConvertVcfTest {
    @Test
    public void convert() {
        VcfConverter vcfConverter = new VcfConverter(b37, VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.retainingCommonBase()));

        // non-symbolic alleles
        // CHR	POS	ID	REF	ALT
        // chr1	12345	rs123456	C	T	6	PASS	.
        GenomicVariant snv = vcfConverter.convert(vcfConverter.parseContig("chr1"), "rs123456", 12345, "C", "T");
        assertThat(snv, equalTo(GenomicVariant.of(chr1, "rs123456", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 12345, "C", "T")));

        // symbolic alleles
        // chr1	12345	.	C	<INS>	6	PASS	SVTYPE=INS;END=12345;SVLEN=200
        GenomicVariant ins = vcfConverter.convertSymbolic(vcfConverter.parseContig("chr1"), "", 12345, 12345, "C", "<INS>", 200);
        assertThat(ins, equalTo(GenomicVariant.of(chr1, "rs123456", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 12345, 12345, "C", "<INS>", 200)));

        // breakend variants
        // 1	12345	bnd_U	C	C[2:321682[	6	PASS	SVTYPE=BND;MATEID=bnd_V;EVENT=tra2
        GenomicBreakendVariant bnd = vcfConverter.convertBreakend(vcfConverter.parseContig("chr1"), "bnd_U", 12345, "C", "C[2:321682[", "bnd_V", "tra2");

        GenomicBreakend left = GenomicBreakend.of(chr1, "bnd_U", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 12346, 12345);
        GenomicBreakend right = GenomicBreakend.of(chr2, "bnd_V", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 321682, 321681);
        assertThat(bnd, equalTo(GenomicBreakendVariant.of("tra2", left, right, "C", "")));

        // tandem repeat variants - at least 50 CAG repeat units, most likely 65
        // chr1	100	.	T	<CNV:TR>	.	.	SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,.
        Map<String, List<String>> info = VcfConverter.parseInfo("SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,.");
        VcfRepeat repeat = VcfRepeatParser.parse(100, List.of("<CNV:TR>"), 0, info::get);
        GenomicRepeatVariant str = vcfConverter.convertRepeat(vcfConverter.parseContig("chr1"), "", 100, repeat.end(), "T", "<CNV:TR>", repeat.repeatAllele());

        RepeatAllele cag = RepeatAllele.of(RepeatSequence.of("CAG", 65, CountConfidenceInterval.unbounded(-15)));
        assertThat(str, equalTo(GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(100, 130), "T", "<CNV:TR>", cag)));
        assertThat(str.changeLength(), equalTo(165));
        assertThat(str.minChangeLength(), equalTo(120));
        assertThat(str.maxChangeLength(), equalTo(CountConfidenceInterval.UNBOUNDED));

        // copy number variants - a single copy of the segment from 101 to 130 has been lost
        // chr1	100	.	T	<CNV>	.	.	SVLEN=30;CN=0	GT	0/1
        GenomicCopyNumberVariant cnv = vcfConverter.convertCopyNumber(vcfConverter.parseContig("chr1"), "", 100, 100 + 30, "T", "<CNV>", AlleleCopyNumber.of(0));
        assertThat(cnv, equalTo(GenomicCopyNumberVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(100, 130), "T", "<CNV>", AlleleCopyNumber.of(0))));
        assertThat(cnv.copyNumberChange(), equalTo(CopyNumberChange.LOSS));
        assertThat(cnv.changeLength(), equalTo(-30));
    }
}
```

When using the HTSJDK the `INFO` fields can be provided to the `VcfRepeatParser` using
`key -> variantContext.getCommonInfo().getAttributeAsStringList(key, ".")`.

The methods above require the caller to know the kind of variant and to read the values it needs from the record.
`VcfConverter.convertAllele` does this for any `ALT` allele of a record, returning an empty `Optional` for alleles which
do not describe a variant, such as `*` or `<NON_REF>`. The `INFO` fields are only read for symbolic and breakend
alleles, as defined from VCF 4.4, while also accepting earlier versions, e.g. taking the absolute value of a negative
`SVLEN`.

In the simplest case, such as a record with a single `ALT` allele, the `ALT` and `INFO` columns can be given as they are:

```java
// chr1	100	.	T	<DEL>	.	PASS	SVLEN=205;CIPOS=-56,20
Optional<GenomicVariant> deletion = vcfConverter.convertAllele(chr1, "", 100, "T", "<DEL>", 0, "SVLEN=205;CIPOS=-56,20");
```

These columns are split each time the method is called. Otherwise, the `INFO` fields are provided by a function of the
form `List<String> get(String key)`. For a record with several `ALT` alleles, split the `INFO` column once with
`VcfConverter.parseInfo` and use the map's `get` for each of its `ALT` alleles:

```java
// chr1	100	.	T	<CNV>,<CNV>	.	.	SVLEN=30,30;CN=1,2	GT:CN	1/2:3
Map<String, List<String>> fields = VcfConverter.parseInfo("SVLEN=30,30;CN=1,2");
List<String> alts = List.of("<CNV>", "<CNV>");
Optional<GenomicVariant> second = vcfConverter.convertAllele(chr1, "", 100, "T", alts, 1, fields::get);

// or with the HTSJDK, for each alt allele
List<String> alts = variantContext.getAlternateAlleles().stream().map(Allele::getDisplayString).toList();
Function<String, List<String>> info = key -> variantContext.getCommonInfo().getAttributeAsStringList(key, ".");
Optional<GenomicVariant> variant = vcfConverter.convertAllele(contig, variantContext.getID(), variantContext.getStart(), variantContext.getReference().getDisplayString(), alts, altIndex, info);
```

Values from the `FORMAT` fields of a sample, such as the total copy number, are not read. Callers writing values in
their own fields, such as Manta's `SVINSLEN`, can be handled by returning these from the function for the key svart
reads.

Multi-allelic sites
===
Another source of errors and confusion for the unprepared are VCF multi-allelic sites where a single VCF record lists two
or more ALT alleles at a position. In order that the variants can be correctly represented they require 'trimming' to their
shortest form, which depending on the untrimmed variant can have a different start to what is displayed in the VCF record.

Again there are several, occasionally opposing, schools of thought on how best to trim a variant left, then right ('right shift')
or right, then left ('left shift'). The HGVS recommends right shifting, whereas VCF requires left shifting. This is further
complicated by requiring a 'padding' base, as VCF does for the reference allele, or removing this base. The svart API 
provides the `VariantTrimmer` class to enable users to perform this in a strand-safe way.

```java
class TrimMultipleAlleleTests {
    @Test
    public void trimMultiAllelicSite() {
        // Given the VCF record:
        // chr1    225725424       .       CTT     C,CT    258.06  FreqFilter      AC=1,1;AF=0.500,0.500;AN=2;DP=7;ExcessHet=3.0103;FS=0.000;MAX_FREQ=3.1360424;MLEAC=1,1;MLEAF=0.500,0.500;MQ=60.00;QD=29.21;SOR=0.941    GT:AD:DP:GQ:PL  1/2:0,4,3:7:58:275,76,58,106,0,85
        Contig chr1 = TestContig.of(1, 249_250_621);
        VariantTrimmer leftShiftingTrimmer = VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.retainingCommonBase());

        GenomicVariant firstAllele = trim(leftShiftingTrimmer, chr1, "", Strand.POSITIVE, CoordinateSystem.oneBased(), 225_725_424, "CTT", "C");
        assertThat(firstAllele, equalTo(GenomicVariant.of(chr1, "", Strand.POSITIVE, CoordinateSystem.oneBased(), 225_725_424, "CTT", "C")));

        GenomicVariant secondAllele = trim(leftShiftingTrimmer, chr1, "", Strand.POSITIVE, CoordinateSystem.oneBased(), 225_725_424, "CTT", "CT");
        assertThat(secondAllele, equalTo(GenomicVariant.of(chr1, "", Strand.POSITIVE, CoordinateSystem.oneBased(), 225_725_424, "CT", "C")));
    }

    private GenomicVariant trim(VariantTrimmer variantTrimmer, Contig contig, String id, Strand strand, CoordinateSystem coordinateSystem, int start, String ref, String alt) {
        VariantPosition trimmed = variantTrimmer.trim(strand, start, ref, alt);
        return GenomicVariant.of(contig, id, strand, coordinateSystem, trimmed.start(), trimmed.ref(), trimmed.alt());
    }
}
```

Svart does not however perform full variant normalisation as this should have been performed as part of the VCF creation. 

BED
==

What about [BED](https://grch37.ensembl.org/info/website/upload/bed.html)? BED provides coordinates of a genomic region in
_standard genomic coordinates_ i.e. left open intervals (a.k.a. zero-based) on the positive strand, but can optionally
indicate the strand on which the feature is located in column 6 with a `+` (forward/positive) or `-` (reverse/negative) character. The code
below shows how these records can be parsed into `GenomicRegion` instances.

```java
class BedTests {
    @Test
    public void parseGenomicRegionFromBedFile() {
        // Load the Human GRCh37.13 assembly
        GenomicAssembly b37 = GenomicAssemblies.GRCh37p13();
        // BED uses left-open coordinates, with positions in standard genomic coordinates (i.e. positive strand), with
        // the 6th column indicating the strand. Using the example from - https://grch37.ensembl.org/info/website/upload/bed.html
        GenomicRegion pos1 = parseBedRecord(b37, "chr7\t127471196\t127472363\tPos1\t0\t+");
        GenomicRegion neg1 = parseBedRecord(b37, "chr7\t127475864\t127477031\tNeg1\t0\t-");

        assertThat(pos1.contigName(), equalTo("7"));
        assertThat(pos1.startOnStrand(Strand.POSITIVE), equalTo(127471196));
        assertThat(pos1.endOnStrand(Strand.POSITIVE), equalTo(127472363));
        assertThat(pos1.strand(), equalTo(Strand.POSITIVE));

        assertThat(neg1.contigName(), equalTo("7"));
        // a new instance on the positive strand can be created using neg1.toPositiveStrand(), however this will create
        // a new object which may not be wanted in the long term, so to avoid this you can use the start/endOnStrand method
        // which will efficiently calculate the result of neg1.withStrand(POSITIVE).start()/.end()
        assertThat(neg1.startOnStrand(Strand.POSITIVE), equalTo(127475864));
        assertThat(neg1.endOnStrand(Strand.POSITIVE), equalTo(127477031));
        assertThat(neg1.strand(), equalTo(Strand.NEGATIVE));
    }

    private GenomicRegion parseBedRecord(GenomicAssembly genomicAssembly, String bedRecord) {
        String[] fields = bedRecord.split("\t");
        Contig contig = genomicAssembly.contigByName(fields[0]);
        Strand strand = Strand.parseStrand(fields[5]);
        int start = strand == Strand.POSITIVE ? Integer.parseInt(fields[1]) : Coordinates.invertCoordinate(CoordinateSystem.zeroBased(), contig, Integer.parseInt(fields[2]));
        int end = strand == Strand.POSITIVE ? Integer.parseInt(fields[2]) : Coordinates.invertCoordinate(CoordinateSystem.zeroBased(), contig, Integer.parseInt(fields[1]));
        return GenomicRegion.of(contig, strand, CoordinateSystem.zeroBased(), start, end);
    }
}
```