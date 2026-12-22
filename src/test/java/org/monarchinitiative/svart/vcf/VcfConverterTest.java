package org.monarchinitiative.svart.vcf;

import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import org.monarchinitiative.svart.*;
import org.monarchinitiative.svart.assembly.GenomicAssembly;
import org.monarchinitiative.svart.ConfidenceInterval;
import org.monarchinitiative.svart.variant.*;
import org.monarchinitiative.svart.sequence.RepeatAllele;
import org.monarchinitiative.svart.sequence.RepeatSequence;
import org.monarchinitiative.svart.sequence.VariantTrimmer;

import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.function.Function;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.equalTo;
import static org.hamcrest.Matchers.instanceOf;
import static org.hamcrest.Matchers.startsWith;
import static org.junit.jupiter.api.Assertions.assertThrows;

class VcfConverterTest {

    private final GenomicAssembly b37 = GenomicAssembly.readAssembly(Path.of("src/test/resources/GCF_000001405.25_GRCh37.p13_assembly_report.txt"));
    private final Contig chr1 = b37.contigById(1);
    private final Contig chr2 = b37.contigById(2);

    private final VcfConverter instance = new VcfConverter(b37, VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.retainingCommonBase()));

    @Nested
    class ConvertNonSymbolicTests {

        @Test
        void convert() {
            // CHR	POS	ID	REF	ALT
            // chr1	12345	rs123456	C	T	6	PASS	.
            GenomicVariant snv = instance.convert(instance.parseContig("chr1"), "rs123456", 12345, "C", "T");
            assertThat(snv, equalTo(GenomicVariant.of(chr1, "rs123456", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 12345, "C", "T")));
        }

        @Test
        void trimsInput() {
            // CHR	POS	ID	REF	ALT
            // chr1	12345	rs123456	C	T	6	PASS	.
            GenomicVariant snv = instance.convert(instance.parseContig("chr1"), "rs123456", 12345, "CCC", "TCC");
            assertThat(snv, equalTo(GenomicVariant.of(chr1, "rs123456", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 12345, "C", "T")));
        }

        @Test
        void throwsExceptionWithMultiAllelicSite() {
            // CHR	POS	ID	REF	ALT
            // chr1	12345	rs123456	CCC	TC, TCC	6	PASS	.
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convert(instance.parseContig("chr1"), "rs123456", 12345, "CCC", "TC, TCC"));
            assertThat(exception.getMessage(), equalTo("Illegal multi-allelic alt allele 'TC, TCC'"));
        }

        @Test
        void throwsExceptionWithSymbolicAllele() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convert(instance.parseContig("chr1"), "rs123456", 12345, "C", "<DEL>"));
            assertThat(exception.getMessage(), equalTo("Illegal symbolic alt allele '<DEL>'"));
        }

        @Test
        void throwsExceptionWithBreakendAllele() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convert(instance.parseContig("chr1"), "rs123456", 12345, "C", "C[2:321682["));
            assertThat(exception.getMessage(), equalTo("Illegal symbolic alt allele 'C[2:321682['"));
        }
    }

    @Nested
    class ConvertSymbolicTests {

        @Test
        void convertSymbolic() {
            // CHR	POS	ID	REF	ALT
            // chr1	12345	.	C	<INS>	6	PASS	SVTYPE=INS;END=12345;SVLEN=200
            GenomicVariant ins = instance.convertSymbolic(instance.parseContig("chr1"), "", 12345, ConfidenceInterval.precise(), 12345, ConfidenceInterval.precise(), "C", "<INS>", 200);
            assertThat(ins, equalTo(GenomicVariant.of(chr1, Strand.POSITIVE, CoordinateSystem.ONE_BASED, 12345, 12345, "C", "<INS>", 200)));
        }

        @Test
        void convertSymbolicWithFullyTrimmedRefAllele() {
            VcfConverter converter = new VcfConverter(b37, VariantTrimmer.rightShiftingTrimmer(VariantTrimmer.removingCommonBase()));
            GenomicSymbolicVariant variant = converter.convertSymbolic(instance.parseContig("chr1"), "", 12345, ConfidenceInterval.precise(), 12345, ConfidenceInterval.precise(), "C", "<INS>", 200);
            assertThat(variant.isSymbolic(), equalTo(true));
            assertThat(variant.contig(), equalTo(chr1));
            assertThat(variant.id(), equalTo(""));
            assertThat(variant.start(), equalTo(12346));
            assertThat(variant.end(), equalTo(12345));
            assertThat(variant.ref(), equalTo(""));
            assertThat(variant.alt(), equalTo("<INS>"));
            assertThat(variant.length(), equalTo(0));
            assertThat(variant.changeLength(), equalTo(200));
        }

        @Test
        void throwsExceptionWithNonSymbolicAllele() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertSymbolic(instance.parseContig("chr1"), "rs123456", 12345, ConfidenceInterval.precise(), 12345, ConfidenceInterval.precise(), "C", "T", 0));
            assertThat(exception.getMessage(), equalTo("Illegal non-symbolic alt allele 'T'"));
        }

        @Test
        void throwsExceptionWithBreakendAllele() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertSymbolic(instance.parseContig("chr1"), "bnd_U", 12345, ConfidenceInterval.precise(), 12345, ConfidenceInterval.precise(), "C", "C[2:321682[", 0));
            assertThat(exception.getMessage(), equalTo("Cannot convert breakend to a symbolic variant: '1-12345-C-C[2:321682['"));
        }
    }

    @Nested
    class ConvertSymbolicRejectsRepeatAndCopyNumberTests {

        @ParameterizedTest
        @ValueSource(strings = {"<CNV:TR>", "<STR12>", "<STR>"})
        void throwsExceptionWithRepeatAllele(String alt) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertSymbolic(chr1, "", 100, 130, "T", alt, 30));
            assertThat(exception.getMessage(), equalTo("Cannot convert repeat allele to a symbolic variant: '1-100-T-" + alt + "'. Use convertRepeat for tandem repeat alleles"));
        }

        @ParameterizedTest
        @ValueSource(strings = {"<CNV:TR>", "<STR12>", "<STR>"})
        void throwsExceptionWithRepeatAlleleAndConfidenceIntervals(String alt) {
            ConfidenceInterval ci = ConfidenceInterval.of(-5, 5);
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertSymbolic(chr1, "", 100, ci, 130, ci, "T", alt, 30));
            assertThat(exception.getMessage(), equalTo("Cannot convert repeat allele to a symbolic variant: '1-100-T-" + alt + "'. Use convertRepeat for tandem repeat alleles"));
        }

        @ParameterizedTest
        @ValueSource(strings = {"<CNV>", "<CNV:GAIN>", "<CN0>"})
        void throwsExceptionWithCopyNumberAllele(String alt) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertSymbolic(chr1, "", 100, 130, "T", alt, 30));
            assertThat(exception.getMessage(), equalTo("Cannot convert copy number allele to a symbolic variant: '1-100-T-" + alt + "'. Use convertCopyNumber for copy number alleles"));
        }

        @Test
        void convertSymbolicDoesNotReadTheClaim() {
            // chrA 2 . T <DEL> . . SVLEN=2;SVCLAIM=D;EVENT=DEL_split_bp_cn
            // convertSymbolic is given the values of the record, not its SVCLAIM, so a <DEL> is a symbolic variant. Use
            // convertCopyNumber for a <DEL> with an SVCLAIM of D, as convertAllele does.
            GenomicVariant deletion = instance.convertSymbolic(chr1, "", 2, 4, "T", "<DEL>", -2);
            assertThat(deletion, instanceOf(GenomicSymbolicVariant.class));
        }
    }

    /**
     * The examples here are taken from the VCF 4.2 to 4.5 specifications. Each is converted using the unparsed ALT and
     * INFO columns of a record at chr1 100 with a REF of T.
     */
    @Nested
    class ConvertAlleleTests {

        private Optional<GenomicVariant> convertAllele(String alts, int altIndex, String info) {
            return instance.convertAllele(chr1, "", 100, "T", alts, altIndex, info);
        }

        private GenomicVariant convertVariant(String alts, int altIndex, String info) {
            return convertAllele(alts, altIndex, info).orElseThrow();
        }

        private static CountConfidenceInterval countConfidenceInterval(int lower, String upper) {
            return upper.equals(".") ? CountConfidenceInterval.unbounded(lower) : CountConfidenceInterval.of(lower, Integer.parseInt(upper));
        }

        @Test
        void sequenceAlleleDoesNotReadInfo() {
            Function<String, List<String>> info = key -> {
                throw new AssertionError("INFO field " + key + " read for a sequence allele");
            };
            Optional<GenomicVariant> snv = instance.convertAllele(chr1, "rs123", 100, "T", List.of("C", "G"), 1, info);
            assertThat(snv, equalTo(Optional.of(instance.convert(chr1, "rs123", 100, "T", "G"))));
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', value = {
                // alts | altIndex | info | end | changeLength
                // The rules for reading the INFO fields are tested in VcfSpecificationTest. These retain the padding base.
                "<DEL>       | 0 | SVLEN=205                          | 305    | -205",
                "<INS>       | 0 | SVLEN=200                          | 100    | 200",
                // a symbolic allele which is not a structural variant covers the REF allele
                "<BND>       | 0 | .                                  | 100    | 0",
        })
        void symbolicAllele(String alts, int altIndex, String info, int end, int changeLength) {
            String alt = alts.split(",")[altIndex];
            GenomicVariant expected = GenomicSymbolicVariant.of(chr1, "", Strand.POSITIVE, Coordinates.oneBased(100, end), "T", alt, changeLength);
            assertThat(convertVariant(alts, altIndex, info), equalTo(expected));
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', value = {
                // alts | altIndex | info | copyNumber | CI lower | CI upper (. = unbounded) | change
                // The examples of the specification are tested in VcfSpecificationTest
                // a fractional copy number
                "<CNV>         | 0 | SVLEN=30;CN=2.6           |  3 | -1 | 0 | GAIN",
                "<CNV>         | 0 | SVLEN=30;CN=0.4           |  0 |  0 | 1 | UNKNOWN",
                // CICN is relative to the CN
                "<CNV>         | 0 | SVLEN=30;CN=3;CICN=-1,1   |  3 | -1 | 1 | GAIN",
                "<CNV>         | 0 | SVLEN=30;CN=3;CICN=-1,.   |  3 | -1 | . | GAIN",
                // the copy number stated by the alt allele
                "<CN0>         | 0 | SVLEN=30                  |  0 |  0 | 0 | LOSS",
                "<CN0>,<CN2>   | 1 | SVLEN=30                  |  2 |  0 | 0 | GAIN",
                "<CNV:GAIN>    | 0 | SVLEN=30                  |  2 |  0 | . | GAIN",
                // before VCF 4.4 the SVLEN could be negative and CN described the segment containing a breakend
                "<CNV>         | 0 | SVTYPE=CNV;END=130         | -1 |  0 | 0 | UNKNOWN",
                "<CNV>,<CNV>   | 0 | SVLEN=-30;CN=3            | -1 |  0 | 0 | UNKNOWN",
        })
        void copyNumberAllele(String alts, int altIndex, String info, int copyNumber, int ciLower, String ciUpper, CopyNumberChange change) {
            GenomicCopyNumberVariant variant = (GenomicCopyNumberVariant) convertVariant(alts, altIndex, info);
            assertThat(variant.coordinates(), equalTo(Coordinates.oneBased(100, 130)));
            assertThat(variant.segmentLength(), equalTo(30));
            assertThat(variant.copyNumber(), equalTo(AlleleCopyNumber.of(copyNumber, countConfidenceInterval(ciLower, ciUpper))));
            assertThat(variant.copyNumberChange(), equalTo(change));
        }

        @Test
        void expansionHunterAllele() {
            // chr9 27573526 . C <STR2>,<STR349> . PASS SVTYPE=STR;END=27573544;REF=3;RL=18;RU=GGCCCC;REPID=ALS
            Contig chr9 = instance.parseContig("9");
            GenomicVariant variant = instance.convertAllele(chr9, "", 27573526, "C", "<STR2>,<STR349>", 1, "SVTYPE=STR;END=27573544;REF=3;RL=18;RU=GGCCCC;REPID=ALS").orElseThrow();
            RepeatAllele ggcccc349 = RepeatAllele.of(RepeatSequence.of("GGCCCC", 349));
            assertThat(variant, equalTo(GenomicRepeatVariant.of(chr9, Strand.POSITIVE, Coordinates.oneBased(27573526, 27573544), "C", "<STR349>", ggcccc349)));
        }

        @Test
        void breakendAllele() {
            // 1 12345 bnd_U C C[2:321682[ 6 PASS SVTYPE=BND;MATEID=bnd_V;EVENT=tra2
            GenomicVariant variant = instance.convertAllele(chr1, "bnd_U", 12345, "C", "C[2:321682[", 0, "SVTYPE=BND;MATEID=bnd_V;EVENT=tra2").orElseThrow();
            assertThat(variant, equalTo(instance.convertBreakend(chr1, "bnd_U", 12345, "C", "C[2:321682[", "bnd_V", "tra2")));
        }

        @Test
        void parseInfoOnceForEachRecord() {
            // chr1 100 . T <CNV>,<CNV> . . SVLEN=30,30;CN=1,2
            Map<String, List<String>> info = VcfConverter.parseInfo("SVLEN=30,30;CN=1,2");
            List<String> alts = List.of("<CNV>", "<CNV>");
            for (int i = 0; i < alts.size(); i++) {
                assertThat(instance.convertAllele(chr1, "", 100, "T", alts, i, info::get), equalTo(convertAllele("<CNV>,<CNV>", i, "SVLEN=30,30;CN=1,2")));
            }
        }

        @Test
        void infoFunctionCanSupplyCallerSpecificFields() {
            // Manta writes the length of an insertion as SVINSLEN
            Map<String, List<String>> fields = VcfConverter.parseInfo("SVTYPE=INS;END=100;SVINSLEN=200");
            Function<String, List<String>> info = key -> fields.get(key.equals("SVLEN") ? "SVINSLEN" : key);
            GenomicVariant variant = instance.convertAllele(chr1, "", 100, "T", List.of("<INS>"), 0, info).orElseThrow();
            assertThat(variant.changeLength(), equalTo(200));
        }

        @Test
        void throwsExceptionWithoutLength() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> convertAllele("<DEL>", 0, "SVTYPE=DEL"));
            assertThat(exception.getMessage(), equalTo("SVLEN or END must be specified for an <DEL> allele: '1-100-T-<DEL>'"));
        }

        @Test
        void throwsExceptionWithoutInsertionLength() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> convertAllele("<INS>", 0, "END=100"));
            assertThat(exception.getMessage(), equalTo("SVLEN must be specified for an <INS> allele: '1-100-T-<INS>'"));
        }

        @Test
        void throwsExceptionWithWrongNumberOfValues() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> convertAllele("<DEL>,<DUP>,<INV>", 0, "SVLEN=10,20"));
            assertThat(exception.getMessage(), equalTo("Expected 1 or 3 values for SVLEN but found 2 [10, 20]"));
        }

        @Test
        void throwsExceptionWithNegativeCopyNumber() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> convertAllele("<CNV>", 0, "SVLEN=30;CN=-1"));
            assertThat(exception.getMessage(), equalTo("Illegal CN value '-1'. Expected a copy number of zero or greater"));
        }

        @Test
        void throwsExceptionWithAltIndexOutOfRange() {
            assertThrows(IndexOutOfBoundsException.class, () -> convertAllele("<DEL>", 1, "SVLEN=30"));
        }
    }

    @Nested
    class ConvertCopyNumberTests {

        private final VcfConverter removing = new VcfConverter(b37, VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.removingCommonBase()));

        @Test
        void convertAlleleCopyNumbers() {
            // chr1 100 . T <CNV>,<CNV> . . SVLEN=30,30;CN=1,2 GT:CN 1/2:3
            GenomicCopyNumberVariant one = instance.convertCopyNumber(chr1, "", 100, 130, "T", "<CNV>", AlleleCopyNumber.of(1));
            GenomicCopyNumberVariant two = instance.convertCopyNumber(chr1, "", 100, 130, "T", "<CNV>", AlleleCopyNumber.of(2));
            assertThat(one, equalTo(GenomicCopyNumberVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(100, 130), "T", "<CNV>", AlleleCopyNumber.of(1))));
            assertThat(one.copyNumberChange(), equalTo(CopyNumberChange.NEUTRAL));
            assertThat(two.copyNumberChange(), equalTo(CopyNumberChange.GAIN));
            assertThat(two.segmentLength(), equalTo(30));
            assertThat(two.changeLength(), equalTo(30));
        }

        @Test
        void convertUnknownCopyNumber() {
            // chr1 100 . T <CNV> . . SVLEN=30 GT:CN .:3
            GenomicCopyNumberVariant cnv = instance.convertCopyNumber(chr1, "", 100, 130, "T", "<CNV>", AlleleCopyNumber.unknown());
            assertThat(cnv.copyNumber().isKnown(), equalTo(false));
            assertThat(cnv.copyNumberChange(), equalTo(CopyNumberChange.UNKNOWN));
        }

        @Test
        void convertCopyNumberStatedByAlt() {
            GenomicCopyNumberVariant cnv = instance.convertCopyNumber(chr1, "", 100, 130, "T", "<CN0>", AlleleCopyNumber.unknown());
            assertThat(cnv.copyNumber(), equalTo(AlleleCopyNumber.of(0)));
            assertThat(cnv.copyNumberChange(), equalTo(CopyNumberChange.LOSS));
            assertThat(cnv.changeLength(), equalTo(-30));
        }

        @Test
        void convertImprecise() {
            ConfidenceInterval ciPos = ConfidenceInterval.of(-10, 10);
            ConfidenceInterval ciEnd = ConfidenceInterval.of(-20, 20);
            CountConfidenceInterval ciCn = CountConfidenceInterval.of(-1, 0);
            GenomicCopyNumberVariant retained = instance.convertCopyNumber(chr1, "cnv1", 100, ciPos, 130, ciEnd, "T", "<CNV>", AlleleCopyNumber.of(3, ciCn));
            assertThat(retained.coordinates(), equalTo(Coordinates.of(CoordinateSystem.ONE_BASED, 100, ciPos, 130, ciEnd)));
            assertThat(retained.copyNumber().confidenceInterval(), equalTo(ciCn));
            assertThat(retained.isPrecise(), equalTo(false));

            GenomicCopyNumberVariant removed = removing.convertCopyNumber(chr1, "cnv1", 100, ciPos, 130, ciEnd, "T", "<CNV>", AlleleCopyNumber.of(3, ciCn));
            assertThat(removed.coordinates(), equalTo(Coordinates.of(CoordinateSystem.ONE_BASED, 101, ciPos, 130, ciEnd)));
            assertThat(removed.ref(), equalTo(""));
            assertThat(removed.id(), equalTo("cnv1"));
            assertThat(removed.changeLength(), equalTo(retained.changeLength()));
        }

        @ParameterizedTest
        @ValueSource(strings = {"<INV>", "<INS>", "<CNV:TR>", "C[2:321682["})
        void throwsExceptionWithNonCopyNumberAllele(String alt) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertCopyNumber(chr1, "", 100, 130, "T", alt, AlleleCopyNumber.of(2)));
            assertThat(exception.getMessage(), startsWith("Illegal copy number alt allele '" + alt + "'"));
        }

        @Test
        void convertDeletionWithAbundanceClaim() {
            // chrA 2 . T <DEL> . . SVLEN=2;SVCLAIM=D;EVENT=DEL_split_bp_cn
            GenomicCopyNumberVariant cnv = instance.convertCopyNumber(chr1, "", 2, 4, "T", "<DEL>", AlleleCopyNumber.unknown());
            assertThat(cnv.copyNumber(), equalTo(AlleleCopyNumber.of(0)));
            assertThat(cnv.changeLength(), equalTo(-2));
        }

        @Test
        void throwsExceptionWithMultiAllelicAlt() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertCopyNumber(chr1, "", 100, 130, "T", "<CNV>,<CNV>", AlleleCopyNumber.of(2)));
            assertThat(exception.getMessage(), equalTo("Illegal multi-allelic alt allele '<CNV>,<CNV>'"));
        }
    }

    @Nested
    class ConvertGenomicBreakendTests {

        @Test
        void convertBreakend() {
            // CHR	POS	ID	REF	ALT
            // 1	12345	bnd_U	C	C[2:321682[	6	PASS	SVTYPE=BND;MATEID=bnd_V;EVENT=tra2
            GenomicVariant bnd = instance.convertBreakend(instance.parseContig("chr1"), "bnd_U", 12345, ConfidenceInterval.precise(), "C", "C[2:321682[", ConfidenceInterval.precise(), "bnd_V", "tra2");

            GenomicBreakend left = GenomicBreakend.of(chr1, "bnd_U", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 12346, 12345);
            GenomicBreakend right = GenomicBreakend.of(chr2, "bnd_V", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 321682, 321681);
            assertThat(bnd, equalTo(GenomicBreakendVariant.of("tra2", left, right, "C", "")));
        }

        @Test
        void convertBreakendWithBuilder() {
            // CHR	POS	ID	REF	ALT
            // 1	12345	bnd_U	C	C[2:321682[	6	PASS	SVTYPE=BND;MATEID=bnd_V;EVENT=tra2
            GenomicBreakendVariant bnd = instance.convertBreakend(instance.parseContig("1"), "bnd_U", 12345, ConfidenceInterval.precise(), "C", "C[2:321682[", ConfidenceInterval.precise(), "bnd_V", "tra2");
            GenomicBreakend left = GenomicBreakend.of(chr1, "bnd_U", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 12346, 12345);
            GenomicBreakend right = GenomicBreakend.of(chr2, "bnd_V", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 321682, 321681);
            assertThat(bnd, equalTo(GenomicBreakendVariant.of("tra2", left, right, "C", "")));
        }

        @Test
        void throwsExceptionWithNonSymbolicAllele() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertBreakend(instance.parseContig("chr1"), "rs123456", 12345, ConfidenceInterval.precise(), "C", "T", ConfidenceInterval.precise(), "", ""));
            assertThat(exception.getMessage(), equalTo("Illegal non-breakend alt allele 'T'"));
        }

        @Test
        void throwsExceptionWithSymbolicAllele() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertBreakend(instance.parseContig("chr1"), "rs123456", 12345, ConfidenceInterval.precise(), "C", "<DEL>", ConfidenceInterval.precise(), "", ""));
            assertThat(exception.getMessage(), equalTo("Illegal non-breakend alt allele '<DEL>'"));
        }
    }

    /**
     * The examples here are taken from the tandem repeats section of the VCF 4.5 specification, where the reference
     * contains a (CAG)10 repeat at positions 101 to 130 inclusive.
     */
    @Nested
    class ConvertRepeatTests {

        private static final String CAG_10 = "CAG".repeat(10);
        private static final String CAG_30 = "CAG".repeat(30);

        private final RepeatAllele cag30 = RepeatAllele.of(RepeatSequence.of("CAG", 30));
        private final VcfConverter removing = new VcfConverter(b37, VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.removingCommonBase()));

        @Test
        void convertSymbolicRepeat() {
            // chr1 100 cnv_notation T <CNV:TR>,<CNV:TR> . . SVLEN=30,30;CN=3,0.9666;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12
            GenomicRepeatVariant expansion = instance.convertRepeat(instance.parseContig("chr1"), "cnv_notation", 100, 100 + 30, "T", "<CNV:TR>", cag30);
            assertThat(expansion, equalTo(GenomicRepeatVariant.of(chr1, "cnv_notation", Strand.POSITIVE, Coordinates.oneBased(100, 130), "T", "<CNV:TR>", cag30)));
            assertThat(expansion.id(), equalTo("cnv_notation"));
            assertThat(expansion.variantType(), equalTo(VariantType.CNV_TR));
            assertThat(expansion.referenceLength(), equalTo(30));
            assertThat(expansion.changeLength(), equalTo(60));

            RepeatAllele contracted = RepeatAllele.of(RepeatSequence.of("CAG", 5), RepeatSequence.of("CA", 1), RepeatSequence.of("CAG", 4));
            GenomicRepeatVariant contraction = instance.convertRepeat(instance.parseContig("chr1"), "cnv_notation", 100, 100 + 30, "T", "<CNV:TR>", contracted);
            assertThat(contraction, equalTo(GenomicRepeatVariant.of(chr1, "cnv_notation", Strand.POSITIVE, Coordinates.oneBased(100, 130), "T", "<CNV:TR>", contracted)));
            assertThat(contraction.referenceLength(), equalTo(30));
            assertThat(contraction.changeLength(), equalTo(-1));
        }

        @Test
        void convertSymbolicRepeatRemovingPaddingBase() {
            GenomicRepeatVariant expansion = removing.convertRepeat(chr1, "cnv_notation", 100, 130, "T", "<CNV:TR>", cag30);
            assertThat(expansion, equalTo(GenomicRepeatVariant.of(chr1, "cnv_notation", Strand.POSITIVE, Coordinates.oneBased(101, 130), "", "<CNV:TR>", cag30)));
            assertThat(expansion.length(), equalTo(30));
            assertThat(expansion.referenceLength(), equalTo(30));
            assertThat(expansion.changeLength(), equalTo(60));
        }

        @Test
        void convertImpreciseSymbolicRepeat() {
            // chr1 100 . T <CNV:TR> . . SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,.
            RepeatAllele atLeast50 = RepeatAllele.of(RepeatSequence.of("CAG", 65, CountConfidenceInterval.unbounded(-15)));
            GenomicRepeatVariant variant = removing.convertRepeat(chr1, "", 100, 130, "T", "<CNV:TR>", atLeast50);
            assertThat(variant, equalTo(GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(101, 130), "", "<CNV:TR>", atLeast50)));
            assertThat(variant.isPrecise(), equalTo(false));
            assertThat(variant.changeLength(), equalTo(165));
            assertThat(variant.minChangeLength(), equalTo(120));
            assertThat(variant.maxChangeLength(), equalTo(CountConfidenceInterval.UNBOUNDED));
        }

        @Test
        void convertSymbolicRepeatWithImpreciseCoordinates() {
            ConfidenceInterval ciPos = ConfidenceInterval.of(-3, 3);
            ConfidenceInterval ciEnd = ConfidenceInterval.of(-6, 6);
            GenomicRepeatVariant retained = instance.convertRepeat(chr1, "", 100, ciPos, 130, ciEnd, "T", "<CNV:TR>", cag30);
            assertThat(retained, equalTo(GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(100, ciPos, 130, ciEnd), "T", "<CNV:TR>", cag30)));
            assertThat(retained.isPrecise(), equalTo(false));
            assertThat(retained.hasPreciseAlleleLength(), equalTo(true));

            GenomicRepeatVariant removed = removing.convertRepeat(chr1, "", 100, ciPos, 130, ciEnd, "T", "<CNV:TR>", cag30);
            assertThat(removed, equalTo(GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(101, ciPos, 130, ciEnd), "", "<CNV:TR>", cag30)));
            assertThat(removed.startConfidenceInterval(), equalTo(ciPos));
            assertThat(removed.endConfidenceInterval(), equalTo(ciEnd));
        }

        @Test
        void convertSymbolicRepeatKeepsTheTypeOfTheAllele() {
            // ExpansionHunter uses <STRn> where n is the number of repeat units
            RepeatAllele cag50 = RepeatAllele.of(RepeatSequence.of("CAG", 50));
            GenomicRepeatVariant variant = removing.convertRepeat(chr1, "", 100, 130, "T", "<STR50>", cag50);
            assertThat(variant.alt(), equalTo("<STR50>"));
            assertThat(variant.variantType(), equalTo(VariantType.STR));
            assertThat(variant.changeLength(), equalTo(120));
        }

        @Test
        void convertNovelSymbolicRepeat() {
            // a repeat which is not in the reference has an empty reference repeat tract, so the end is the POS
            RepeatAllele gaa12 = RepeatAllele.of(RepeatSequence.of("GAA", 12));
            GenomicRepeatVariant retained = instance.convertRepeat(chr1, "", 100, 100, "T", "<CNV:TR>", gaa12);
            assertThat(retained, equalTo(GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(100, 100), "T", "<CNV:TR>", gaa12)));
            assertThat(retained.referenceLength(), equalTo(0));
            assertThat(retained.changeLength(), equalTo(36));

            GenomicRepeatVariant removed = removing.convertRepeat(chr1, "", 100, 100, "T", "<CNV:TR>", gaa12);
            assertThat(removed, equalTo(GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(101, 100), "", "<CNV:TR>", gaa12)));
            assertThat(removed.length(), equalTo(0));
            assertThat(removed.changeLength(), equalTo(36));
        }

        @Test
        void convertResolvedRepeatIsNotTrimmed() {
            // "the variants can be represented directly in a single record with a REF of: CAGCAGCAGCAGCAGCAGCAGCAGCAGCAG"
            GenomicRepeatVariant expected = GenomicRepeatVariant.of(chr1, "precise", Strand.POSITIVE, Coordinates.oneBased(101, 130), CAG_10, CAG_30, cag30);
            assertThat(instance.convertRepeat(chr1, "precise", 101, 130, CAG_10, CAG_30, cag30), equalTo(expected));
            assertThat(removing.convertRepeat(chr1, "precise", 101, 130, CAG_10, CAG_30, cag30), equalTo(expected));
            assertThat(expected.isSymbolic(), equalTo(false));
            assertThat(expected.variantType(), equalTo(VariantType.REPEAT));
            assertThat(expected.changeLength(), equalTo(60));

            // the same alleles as a sequence variant are trimmed to the inserted bases
            GenomicVariant insertion = removing.convert(chr1, "precise", 101, CAG_10, CAG_30);
            assertThat(insertion.variantType(), equalTo(VariantType.INS));
            assertThat(insertion.ref(), equalTo(""));
            assertThat(insertion.alt(), equalTo("CAG".repeat(20)));
        }

        @Test
        void throwsExceptionWhenEndDoesNotMatchResolvedRef() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertRepeat(chr1, "", 101, 131, CAG_10, CAG_30, cag30));
            assertThat(exception.getMessage(), startsWith("Ref allele length of 30 inconsistent with"));
        }

        @Test
        void throwsExceptionWithMultiAllelicSite() {
            Exception symbolic = assertThrows(IllegalArgumentException.class, () -> instance.convertRepeat(chr1, "", 100, 130, "T", "<CNV:TR>,<CNV:TR>", cag30));
            assertThat(symbolic.getMessage(), equalTo("Illegal multi-allelic alt allele '<CNV:TR>,<CNV:TR>'"));
            Exception resolved = assertThrows(IllegalArgumentException.class, () -> instance.convertRepeat(chr1, "", 101, 130, CAG_10, CAG_30 + "," + CAG_10, cag30));
            assertThat(resolved.getMessage(), startsWith("Illegal multi-allelic alt allele '"));
        }

        @Test
        void throwsExceptionWithNonRepeatSymbolicAllele() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertRepeat(chr1, "", 100, 130, "T", "<DEL>", cag30));
            assertThat(exception.getMessage(), startsWith("Illegal repeat alt allele '<DEL>'"));
        }

        @Test
        void throwsExceptionWithBreakendAllele() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> instance.convertRepeat(chr1, "", 100, 130, "T", "T[2:321682[", cag30));
            assertThat(exception.getMessage(), startsWith("Illegal repeat alt allele 'T[2:321682['"));
        }
    }
}
