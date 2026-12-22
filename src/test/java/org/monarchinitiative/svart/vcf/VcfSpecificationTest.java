package org.monarchinitiative.svart.vcf;

import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.monarchinitiative.svart.*;
import org.monarchinitiative.svart.assembly.AssignedMoleculeType;
import org.monarchinitiative.svart.assembly.GenomicAssembly;
import org.monarchinitiative.svart.assembly.SequenceRole;
import org.monarchinitiative.svart.sequence.RepeatAllele;
import org.monarchinitiative.svart.sequence.RepeatSequence;
import org.monarchinitiative.svart.sequence.VariantTrimmer;

import java.nio.file.Path;
import java.util.List;
import java.util.Optional;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.*;
import static org.junit.jupiter.api.Assertions.assertThrows;

/**
 * Tests {@link VcfConverter#convertAllele} against the text and examples of the VCF specification. Each nested class is
 * a section of the <a href="https://samtools.github.io/hts-specs/VCFv4.5.pdf">VCF 4.5 specification</a>, quoting the
 * text being tested, followed by the examples of the same section in VCF 4.4 and 4.2 where these differ. Where svart
 * departs from the text, the test says so and why.
 * <p>
 * The converter removes the padding base, so the start and end of each variant are those of the bases it changes,
 * e.g. the {@literal <DEL>} at POS 2 with SVLEN=2 starts at 3 and ends at 4. An insertion has an end one less than its
 * start, as it changes no reference bases.
 */
class VcfSpecificationTest {

    private static final GenomicAssembly b37 = GenomicAssembly.readAssembly(Path.of("src/test/resources/GCF_000001405.25_GRCh37.p13_assembly_report.txt"));
    private static final VcfConverter converter = new VcfConverter(b37, VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.removingCommonBase()));

    /**
     * The contig of the examples in 5.3 Encoding Structural Variants:
     * "The sequence of chrA in this example is ATGCGAAAAAAATGT."
     */
    private static final Contig chrA = Contig.of(1, "chrA", SequenceRole.ASSEMBLED_MOLECULE, "A", AssignedMoleculeType.CHROMOSOME, 1_000_000, "", "", "chrA");
    private static final VcfConverter chrAConverter = new VcfConverter(GenomicAssembly.of("chrA", "Homo sapiens", "9606", "", "", "", "", List.of(chrA)), VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.removingCommonBase()));

    /**
     * Converts the ALT allele of a VCF record given as its tab or space separated CHROM, POS, ID, REF, ALT, QUAL, FILTER
     * and INFO columns, as written in the specification.
     */
    private static Optional<GenomicVariant> convert(String record, int altIndex) {
        String[] columns = record.strip().split("\\s+");
        VcfConverter vcfConverter = columns[0].equals("chrA") ? chrAConverter : converter;
        Contig contig = vcfConverter.parseContig(columns[0].replace("chr", ""));
        String info = columns.length > 7 ? columns[7] : ".";
        return vcfConverter.convertAllele(columns[0].equals("chrA") ? chrA : contig, columns[2], Integer.parseInt(columns[1]), columns[3], columns[4], altIndex, info);
    }

    private static GenomicVariant convert(String record) {
        return convert(record, 0).orElseThrow();
    }

    private static void assertVariant(GenomicVariant variant, int start, int end, int changeLength) {
        assertThat("start-end changeLength", variant.start() + "-" + variant.end() + " " + variant.changeLength(), equalTo(start + "-" + end + " " + changeLength));
    }

    private static void assertConfidenceIntervals(GenomicVariant variant, ConfidenceInterval ciPos, ConfidenceInterval ciEnd) {
        assertThat("CIPOS", variant.coordinates().startConfidenceInterval(), equalTo(ciPos));
        assertThat("CIEND", variant.coordinates().endConfidenceInterval(), equalTo(ciEnd));
    }

    private static ConfidenceInterval ci(int lower, int upper) {
        return ConfidenceInterval.of(lower, upper);
    }

    /**
     * 1.4.5 Alternative allele field format
     */
    @Nested
    class AlternativeAlleleFieldFormat {

        @ParameterizedTest
        @DisplayName("The presence of a subtype does not change either the copy number or breakpoint interpretation of a symbolic structural variant allele.")
        @CsvSource(delimiter = '|', textBlock = """
                # type        | subtype
                <DEL>         | <DEL:ME>
                <DEL>         | <DEL:ME:ALU>
                <DUP>         | <DUP:TANDEM>
                <INS>         | <INS:ME>
                <INS>         | <INS:ME:L1>
                """)
        void subtypeDoesNotChangeTheInterpretation(String type, String subtype) {
            GenomicVariant variant = convert("1 100 . T " + type + " . . SVLEN=30");
            GenomicVariant subtypeVariant = convert("1 100 . T " + subtype + " . . SVLEN=30");
            assertThat(subtypeVariant.coordinates(), equalTo(variant.coordinates()));
            assertThat(subtypeVariant.changeLength(), equalTo(variant.changeLength()));
            assertThat(subtypeVariant.alt(), equalTo(subtype));
        }

        @Test
        @DisplayName("Note that the position of symbolic structural variant alleles is the position of the base immediately preceding the variant.")
        void positionIsTheBasePrecedingTheVariant() {
            assertVariant(convert("1 100 . T <DEL> . . SVLEN=30"), 101, 130, -30);
        }
    }

    /**
     * 1.6.1 Fixed fields
     */
    @Nested
    class FixedFields {

        @ParameterizedTest
        @DisplayName("Each allele in this list must be one of: a non-empty String of bases (A,C,G,T,N; case insensitive); the `*' symbol (allele missing due to overlapping deletion); the MISSING value `.' (no variant); an angle-bracketed ID String (\"<ID>\"); the unspecified allele \"<*>\"; or a breakend replacement string")
        @CsvSource(delimiter = '|', textBlock = """
                # ALT          | kind, or empty for an allele which does not describe a variant
                A              | GenomicSequenceVariant
                TTT            | GenomicSequenceVariant
                *              |
                .              |
                <DEL>          | GenomicSymbolicVariant
                <*>            |
                T[2:321682[    | GenomicBreakendVariant
                T.             | GenomicBreakendVariant
                """)
        void altAlleles(String alt, String kind) throws ClassNotFoundException {
            Optional<GenomicVariant> variant = convert("1 100 . T " + alt + " . . SVLEN=30;MATEID=bnd_V", 0);
            if (kind == null) {
                assertThat(variant, equalTo(Optional.empty()));
            } else {
                assertThat(variant.orElseThrow(), instanceOf(Class.forName("org.monarchinitiative.svart." + kind)));
            }
        }

        @Test
        @DisplayName("If any of the ALT alleles is a symbolic allele then the padding base is required and POS denotes the coordinate of the base preceding the polymorphism.")
        void symbolicAllelePaddingBase() {
            // the deletion of bases 101 to 130
            assertVariant(convert("1 100 . T <DEL> . . SVLEN=30"), 101, 130, -30);
            // the padding base is required of a sequence allele in the same record
            assertVariant(convert("1 100 . TC T,<DEL> . . SVLEN=.,30", 0).orElseThrow(), 101, 101, -1);
            assertVariant(convert("1 100 . TC T,<DEL> . . SVLEN=.,30", 1).orElseThrow(), 101, 130, -30);
        }

        @Test
        @DisplayName("The exception to this is the <*> symbolic allele for which the reference call interval includes the POS base.")
        void unspecifiedAlleleIsNotAVariant() {
            assertThat(convert("1 4370 . G <*> . . END=4383", 0), equalTo(Optional.empty()));
        }

        @Test
        @DisplayName("END: This is a computed field that, when present, must be set to the maximum end reference position of the alleles")
        void endIsTheEndOfTheLongestAllele() {
            // VCF 4.4 - "END position of the longest variant described in this record". The SVLEN of each allele is used.
            String record = "1 100 . T <DEL>,<DEL> . . SVLEN=10,20;END=120";
            assertVariant(convert(record, 0).orElseThrow(), 101, 110, -10);
            assertVariant(convert(record, 1).orElseThrow(), 101, 120, -20);
        }

        @Test
        @DisplayName("svart: END is used for an allele without an SVLEN, which is only the end of that allele for the longest allele")
        void endWithoutSvLenIsTheEndOfTheLongestAllele() {
            // A record without SVLEN for each allele cannot give the end of the shorter alleles, so END is used for each
            String record = "1 100 . T <DEL>,<DEL> . . END=120";
            assertVariant(convert(record, 0).orElseThrow(), 101, 120, -20);
            assertVariant(convert(record, 1).orElseThrow(), 101, 120, -20);
        }
    }

    /**
     * 3 INFO keys used for structural variants
     */
    @Nested
    class InfoKeysUsedForStructuralVariants {

        @Test
        @DisplayName("When present, per allele values must be specified for all ALT alleles (including non-structural alleles). Except in lists of strings, the missing value should be used as a placeholder for the ALT alleles for which the key does not have a meaningful value.")
        void perAlleleValuesIncludeNonStructuralAlleles() {
            String record = "1 100 . T TA,<DEL> . . SVLEN=.,30;CIPOS=.,.,-5,5";
            assertVariant(convert(record, 0).orElseThrow(), 101, 100, 1);
            GenomicVariant deletion = convert(record, 1).orElseThrow();
            assertVariant(deletion, 101, 130, -30);
            assertConfidenceIntervals(deletion, ci(-5, 5), ci(-5, 5));
        }

        @Test
        @DisplayName("The empty string should be used to encode missing values in lists of strings.")
        void emptyStringIsAMissingString() {
            String record = "13 123456 bnd_U C C[2:321682[,C. . . MATEID=bnd_V,";
            assertThat(((GenomicBreakendVariant) convert(record, 0).orElseThrow()).mateId(), equalTo("bnd_V"));
            assertThat(((GenomicBreakendVariant) convert(record, 1).orElseThrow()).mateId(), equalTo(""));
        }

        @Test
        @Disabled("svart has no confidence interval which is unspecified, so a missing CIPOS is always precise")
        @DisplayName("IMPRECISE: ALT alleles missing CIPOS are to be interpreted as imprecise variants with an unspecified confidence interval.")
        void impreciseWithoutCiPosIsImprecise() {
            assertThat(convert("1 100 . T <DEL> . . IMPRECISE;SVLEN=30").isPrecise(), equalTo(false));
        }

        @Test
        @DisplayName("If a precise ALT allele is present in a record with the IMPRECISE flag, CIPOS must be explicitly set for that allele, even if it is `0,0`.")
        void preciseAlleleInImpreciseRecord() {
            String record = "1 100 . T <DEL>,<DEL> . . IMPRECISE;SVLEN=10,20;CIPOS=-5,5,0,0";
            assertThat(convert(record, 0).orElseThrow().isPrecise(), equalTo(false));
            assertThat(convert(record, 1).orElseThrow().isPrecise(), equalTo(true));
        }

        @Test
        @DisplayName("END has been deprecated in favour of INFO SVLEN and FORMAT LEN.")
        void svLenIsUsedBeforeEnd() {
            assertVariant(convert("1 100 . T <DEL> . . SVLEN=30;END=200"), 101, 130, -30);
        }

        @Test
        @DisplayName("SVTYPE: This field has been deprecated due to redundancy with ALT.")
        void svTypeIsNotRead() {
            assertVariant(convert("1 100 . T <DEL> . . SVTYPE=DUP;SVLEN=30"), 101, 130, -30);
        }

        @Test
        @DisplayName("SVLEN must be specified for symbolic structural variant alleles.")
        void svLenMustBeSpecified() {
            assertThrows(IllegalArgumentException.class, () -> convert("1 100 . T <DEL> . . ."));
            assertThrows(IllegalArgumentException.class, () -> convert("1 100 . T <INS> . . ."));
        }

        @ParameterizedTest
        @DisplayName("SVLEN is defined for INS, DUP, INV, and DEL symbolic alleles as the number of the inserted, duplicated, inverted, and deleted bases respectively.")
        @CsvSource(delimiter = '|', textBlock = """
                # ALT  | start | end | changeLength
                <INS>  | 101   | 100 |  30
                <DUP>  | 101   | 130 |  30
                <INV>  | 101   | 130 |   0
                <DEL>  | 101   | 130 | -30
                """)
        void svLenIsTheNumberOfBases(String alt, int start, int end, int changeLength) {
            assertVariant(convert("1 100 . T " + alt + " . . SVLEN=30"), start, end, changeLength);
        }

        @Test
        @DisplayName("SVLEN is defined for CNV symbolic alleles as the length of the segment over which the copy number variant is defined.")
        void svLenIsTheLengthOfTheCopyNumberSegment() {
            GenomicCopyNumberVariant variant = (GenomicCopyNumberVariant) convert("1 100 . T <CNV> . . SVLEN=30;CN=2");
            assertVariant(variant, 101, 130, 30);
            assertThat(variant.segmentLength(), equalTo(30));
        }

        @Test
        @DisplayName("The missing value . should be used for all other ALT alleles, including ALT alleles using breakend notation.")
        void svLenIsMissingForBreakends() {
            String record = "13 123456 bnd_U C C[2:321682[,<DEL> . . SVLEN=.,30;MATEID=bnd_V,";
            assertThat(convert(record, 0).orElseThrow(), instanceOf(GenomicBreakendVariant.class));
            assertVariant(convert(record, 1).orElseThrow(), 123457, 123486, -30);
        }

        @Test
        @DisplayName("For backwards compatibility, a missing SVLEN should be inferred from the END field.")
        void missingSvLenIsInferredFromEnd() {
            assertVariant(convert("1 100 . T <DEL> . . END=130"), 101, 130, -30);
            // VCF 4.2 - "SVLEN: Difference in length between REF and ALT alleles", so an inversion had an SVLEN of 0
            assertVariant(convert("1 100 . T <INV> . . SVLEN=0;END=130"), 101, 130, 0);
        }

        @Test
        @DisplayName("For backwards compatibility, the absolute value of SVLEN should be taken and a negative SVLEN should be treated as positive values.")
        void negativeSvLenIsTreatedAsPositive() {
            assertVariant(convert("1 100 . T <DEL> . . SVLEN=-30"), 101, 130, -30);
            // VCF 4.2 - "SVLEN=-100,-110 for a deletion with two distinct alt alleles"
            String record = "1 100 . T <DEL>,<DEL> . . SVLEN=-100,-110";
            assertVariant(convert(record, 0).orElseThrow(), 101, 200, -100);
            assertVariant(convert(record, 1).orElseThrow(), 101, 210, -110);
        }

        @Test
        @DisplayName("CIPOS consists of successive pairs of records indicating the start and end offsets relative to POS of the confidence interval for each ALT allele. For example, CIPOS=-5,5,0,0 indicates a 5bp confidence interval in each direction for the first ALT allele, and an exact position for the second alt allele.")
        void ciPosHasAPairForEachAllele() {
            String record = "1 100 . T <DEL>,<DEL> . . SVLEN=10,20;CIPOS=-5,5,0,0";
            assertThat(convert(record, 0).orElseThrow().coordinates().startConfidenceInterval(), equalTo(ci(-5, 5)));
            assertThat(convert(record, 1).orElseThrow().coordinates().startConfidenceInterval(), equalTo(ConfidenceInterval.precise()));
        }

        @Test
        @DisplayName("VCF 4.2 - CIPOS,Number=2: Confidence interval around POS for imprecise variants")
        void ciPosHasAPairForTheRecord() {
            String record = "1 100 . T <DEL>,<DEL> . . SVLEN=10,20;CIPOS=-5,5";
            assertThat(convert(record, 0).orElseThrow().coordinates().startConfidenceInterval(), equalTo(ci(-5, 5)));
            assertThat(convert(record, 1).orElseThrow().coordinates().startConfidenceInterval(), equalTo(ci(-5, 5)));
        }

        @Test
        @DisplayName("If both IMPRECISE and CIPOS are omitted, CIPOS is implicitly defined as 0,0 for all alleles.")
        void ciPosIsPreciseWhenOmitted() {
            GenomicVariant variant = convert("1 100 . T <DEL> . . SVLEN=30");
            assertConfidenceIntervals(variant, ConfidenceInterval.precise(), ConfidenceInterval.precise());
            assertThat(variant.isPrecise(), equalTo(true));
        }

        @ParameterizedTest
        @DisplayName("Each CIPOS interval must span 0. That is, the lower bound cannot be greater than 0, and the upper bound cannot be less than 0.")
        @CsvSource(delimiter = '|', textBlock = """
                CIPOS=5,10
                CIPOS=-10,-5
                CIPOS=0,0,5,10
                """)
        void ciPosMustSpanZero(String ciPos) {
            String alts = ciPos.split(",").length == 4 ? "<DEL>,<DEL>" : "<DEL>";
            String svLen = ciPos.split(",").length == 4 ? "SVLEN=30,30" : "SVLEN=30";
            assertThrows(IllegalArgumentException.class, () -> convert("1 100 . T " + alts + " . . " + svLen + ";" + ciPos, alts.split(",").length - 1));
        }

        @Test
        @DisplayName("CIEND consists of successive pairs of records encoding the confidence interval start and end offsets relative to the END position inferred by SVLEN for each ALT allele.")
        void ciEndHasAPairForEachAllele() {
            String record = "1 100 . T <DEL>,<DEL> . . SVLEN=10,20;CIEND=-5,5,-2,2";
            assertConfidenceIntervals(convert(record, 0).orElseThrow(), ConfidenceInterval.precise(), ci(-5, 5));
            assertConfidenceIntervals(convert(record, 1).orElseThrow(), ConfidenceInterval.precise(), ci(-2, 2));
        }

        @Test
        @DisplayName("For symbolic structural variants, the first in the pair must not be greater than 0, and the second must not be less than 0.")
        void ciEndMustSpanZero() {
            assertThrows(IllegalArgumentException.class, () -> convert("1 100 . T <DEL> . . SVLEN=30;CIEND=5,10"));
        }

        @Test
        @DisplayName("For all other alleles, both should be the missing value .. For example, CIEND=-5,5,.,. indicates a 5bp confidence interval in each direction around the end position for the first ALT allele, and no CIEND is defined for the second alt allele.")
        void ciEndIsMissingForOtherAlleles() {
            String record = "1 100 . T <DEL>,TA . . SVLEN=30,.;CIEND=-5,5,.,.";
            assertConfidenceIntervals(convert(record, 0).orElseThrow(), ConfidenceInterval.precise(), ci(-5, 5));
            assertVariant(convert(record, 1).orElseThrow(), 101, 100, 1);
        }

        @Test
        @DisplayName("If CIEND is missing, it is assumed to match CIPOS.")
        void missingCiEndMatchesCiPos() {
            assertConfidenceIntervals(convert("1 100 . T <DEL> . . SVLEN=30;CIPOS=-10,10"), ci(-10, 10), ci(-10, 10));
            // for each allele, including where the pair of an allele is missing
            String record = "1 100 . T <DEL>,<DEL> . . SVLEN=10,20;CIPOS=-1,1,-2,2;CIEND=-5,5,.,.";
            assertConfidenceIntervals(convert(record, 0).orElseThrow(), ci(-1, 1), ci(-5, 5));
            assertConfidenceIntervals(convert(record, 1).orElseThrow(), ci(-2, 2), ci(-2, 2));
            // but a CIEND of 0,0 is an exact end
            assertConfidenceIntervals(convert("1 100 . T <DEL> . . SVLEN=30;CIPOS=-10,10;CIEND=0,0"), ci(-10, 10), ConfidenceInterval.precise());
        }

        @Test
        @DisplayName("MATEID,Number=A and EVENT,Number=A: ID of mate breakend, ID of associated event")
        void mateIdAndEventHaveAValueForEachAllele() {
            String record = "13 123456 bnd_U C C[2:321682[,C[17:198983[ . . MATEID=bnd_V,bnd_Z;EVENT=tra1,tra2";
            GenomicBreakendVariant first = (GenomicBreakendVariant) convert(record, 0).orElseThrow();
            GenomicBreakendVariant second = (GenomicBreakendVariant) convert(record, 1).orElseThrow();
            assertThat(first.mateId() + " " + first.eventId(), equalTo("bnd_V tra1"));
            assertThat(second.mateId() + " " + second.eventId(), equalTo("bnd_Z tra2"));
        }

        @Test
        @DisplayName("CILEN consists of successive pairs of records indicating the lower and upper bounds of the SVLEN confidence interval.")
        void ciLenWidensTheEnd() {
            // svart: the END is "inferred by SVLEN", so where there is no CIEND the uncertainty of the end is that of the
            // POS and of the SVLEN
            assertConfidenceIntervals(convert("1 100 . T <DEL> . . SVLEN=30;CILEN=-5,5"), ConfidenceInterval.precise(), ci(-5, 5));
            assertConfidenceIntervals(convert("1 100 . T <DEL> . . SVLEN=30;CIPOS=-10,10;CILEN=-5,5"), ci(-10, 10), ci(-15, 15));
            String record = "1 100 . T <DEL>,<DEL> . . SVLEN=10,20;CILEN=-1,1,-2,2";
            assertConfidenceIntervals(convert(record, 1).orElseThrow(), ConfidenceInterval.precise(), ci(-2, 2));
            // a CIEND is the confidence interval of the end
            assertConfidenceIntervals(convert("1 100 . T <DEL> . . SVLEN=30;CIEND=-2,2;CILEN=-5,5"), ConfidenceInterval.precise(), ci(-2, 2));
        }

        @Test
        @DisplayName("CN,Number=A: Copy number of CNV/breakpoint. CICN consists of successive pairs of records indicating the lower and upper copy number bounds.")
        void copyNumberForEachAllele() {
            // svart: the CICN bounds are offsets relative to the CN, as for the other confidence intervals
            String record = "1 100 . T <CNV>,<CNV> . . SVLEN=30,30;CN=1,3;CICN=0,0,-1,1";
            GenomicCopyNumberVariant first = (GenomicCopyNumberVariant) convert(record, 0).orElseThrow();
            GenomicCopyNumberVariant second = (GenomicCopyNumberVariant) convert(record, 1).orElseThrow();
            assertThat(first.copyNumber(), equalTo(AlleleCopyNumber.of(1)));
            assertThat(second.copyNumber(), equalTo(AlleleCopyNumber.of(3, CountConfidenceInterval.of(-1, 1))));
        }

        @ParameterizedTest
        @DisplayName("SVCLAIM: This field disambiguates the claim being made by DEL and DUP structural variants. DEL/DUP: SVCLAIM must be specified and can be be D, J, or DJ. J and DJ claims indicate a breakpoint between the start and end of the DEL/DUP.")
        @CsvSource(delimiter = '|', textBlock = """
                # ALT       | INFO                       | kind
                <DEL>       | SVLEN=30;SVCLAIM=D         | GenomicCopyNumberVariant
                <DEL>       | SVLEN=30;SVCLAIM=J         | GenomicSymbolicVariant
                <DEL>       | SVLEN=30;SVCLAIM=DJ        | GenomicSymbolicVariant
                <DUP>       | SVLEN=30;SVCLAIM=D         | GenomicCopyNumberVariant
                <DUP>       | SVLEN=30;SVCLAIM=J         | GenomicSymbolicVariant
                <DUP>       | SVLEN=30;SVCLAIM=DJ        | GenomicSymbolicVariant
                # before VCF 4.4 there was no SVCLAIM
                <DEL>       | SVLEN=-30                  | GenomicSymbolicVariant
                # "The presence of a subtype does not change either the copy number or breakpoint interpretation"
                <DEL:ME:ALU> | SVLEN=30;SVCLAIM=D        | GenomicCopyNumberVariant
                <DUP:TANDEM> | SVLEN=30;SVCLAIM=D        | GenomicCopyNumberVariant
                # "CNV: implicit abundance claim (SVCLAIM=D)", "INV/INS: implicit adjacency claims (SVCLAIM=J)"
                <CNV>       | SVLEN=30                   | GenomicCopyNumberVariant
                <CNV>       | SVLEN=30;SVCLAIM=D         | GenomicCopyNumberVariant
                <INV>       | SVLEN=30;SVCLAIM=J         | GenomicSymbolicVariant
                """)
        void svClaimPicksTheKindOfDeletionAndDuplication(String alt, String info, String kind) throws ClassNotFoundException {
            GenomicVariant variant = convert("1 100 . T " + alt + " . . " + info);
            assertThat(variant, instanceOf(Class.forName("org.monarchinitiative.svart." + kind)));
            // whatever the claim, the same bases are changed
            assertThat(variant.coordinates(), equalTo(Coordinates.oneBased(101, 130)));
            assertThat(variant.alt(), equalTo(alt));
        }

        @Test
        @DisplayName("SVCLAIM,Number=A: Claim made by the structural variant call")
        void svClaimHasAValueForEachAllele() {
            String record = "1 100 . T <DEL>,<DEL> . . SVLEN=30,30;SVCLAIM=D,J";
            assertThat(convert(record, 0).orElseThrow(), instanceOf(GenomicCopyNumberVariant.class));
            assertThat(convert(record, 1).orElseThrow(), instanceOf(GenomicSymbolicVariant.class));
        }
    }

    /**
     * 5.3 Encoding Structural Variants
     * <pre>
     * #CHROM POS ID   REF ALT       QUAL FILTER INFO                                             FORMAT sample
     * chrA   2   .    TGC T         .    .      EVENT=DEL_seq                                        GT    0/1
     * chrA   2   .    T   <DEL>     .    .      SVLEN=2;SVCLAIM=DJ;EVENT=DEL_symbolic                GT    0/1
     * chrA   2 delbp1 T   T[chrA:5[ .    .      MATEID=delbp2;EVENT=DEL_split_bp_cn                  GT    0/1
     * chrA   2 delbp2 A   ]chrA:2]A .    .      MATEID=delbp1;EVENT=DEL_split_bp_cn                  GT    0/1
     * chrA   2   .    T   <DEL>     .    .      SVLEN=2;SVCLAIM=D;EVENT=DEL_split_bp_cn              GT    0/1
     * chrA   5   .    G   GAAA      .    .      EVENT=homology_seq                                   GT    1/1
     * chrA   5   .    G   <DUP>     .    .      SVLEN=3;CIPOS=0,5;EVENT=homology_dup                 GT    0/1
     * chrA   14  .    T   <INS>     .    .      IMPRECISE;SVLEN=100;CILEN=-50,50;CIPOS=-10,10        GT    0/1
     * chrA   14  .    G   .CCCCCCG  .    .      EVENT=single_breakend                                GT    0/1
     * </pre>
     * The VCF 4.4 example is the same, with an END on the {@literal <DEL>} and {@literal <INS>} records.
     */
    @Nested
    class EncodingStructuralVariants {

        @Test
        @DisplayName("A simple deletion; The same deletion in symbolic notation")
        void deletion() {
            GenomicVariant sequence = convert("chrA 2 . TGC T . . EVENT=DEL_seq");
            GenomicVariant symbolic = convert("chrA 2 . T <DEL> . . SVLEN=2;SVCLAIM=DJ;EVENT=DEL_symbolic");
            // the deletion of GC
            assertVariant(sequence, 3, 4, -2);
            assertThat(symbolic.coordinates(), equalTo(sequence.coordinates()));
            assertThat(symbolic.changeLength(), equalTo(sequence.changeLength()));
            // VCF 4.4
            assertThat(convert("chrA 2 . T <DEL> . . SVLEN=2;SVCLAIM=DJ;EVENT=DEL_symbolic;END=4"), equalTo(symbolic));
        }

        @Test
        @DisplayName("The same deletion split into constituent breakpoint and copy number records")
        void deletionSplitIntoBreakpointAndCopyNumberRecords() {
            GenomicBreakendVariant delbp1 = (GenomicBreakendVariant) convert("chrA 2 delbp1 T T[chrA:5[ . . MATEID=delbp2;EVENT=DEL_split_bp_cn");
            assertThat(delbp1.eventId(), equalTo("DEL_split_bp_cn"));
            assertThat(delbp1.mateId(), equalTo("delbp2"));
            // the base before the deletion, at 2, is joined to the base after it, at 5
            assertThat(delbp1.left().withStrand(Strand.POSITIVE).end(), equalTo(2));
            assertThat(delbp1.right().withStrand(Strand.POSITIVE).start(), equalTo(5));
            // The specification gives delbp2 as 'chrA 2 delbp2 A ]chrA:2]A', which is not the base at 2. The mate of
            // delbp1 is the G at 5.
            GenomicBreakendVariant delbp2 = (GenomicBreakendVariant) convert("chrA 5 delbp2 G ]chrA:2]G . . MATEID=delbp1;EVENT=DEL_split_bp_cn");
            assertThat(delbp2.mateId(), equalTo("delbp1"));
            assertThat(delbp2.left().withStrand(Strand.POSITIVE).start(), equalTo(5));
            assertThat(delbp2.right().withStrand(Strand.POSITIVE).end(), equalTo(2));
            // the copy number record, SVCLAIM=D, is a loss of the segment
            GenomicCopyNumberVariant copyNumber = (GenomicCopyNumberVariant) convert("chrA 2 . T <DEL> . . SVLEN=2;SVCLAIM=D;EVENT=DEL_split_bp_cn");
            assertVariant(copyNumber, 3, 4, -2);
            assertThat(copyNumber.copyNumber(), equalTo(AlleleCopyNumber.of(0)));
            assertThat(copyNumber.copyNumberChange(), equalTo(CopyNumberChange.LOSS));
        }

        @Test
        @DisplayName("A poly A expansion; The same poly A expansion represented as a duplication")
        void polyAExpansion() {
            GenomicVariant sequence = convert("chrA 5 . G GAAA . . EVENT=homology_seq");
            assertVariant(sequence, 6, 5, 3);
            GenomicVariant duplication = convert("chrA 5 . G <DUP> . . SVLEN=3;CIPOS=0,5;EVENT=homology_dup");
            assertVariant(duplication, 6, 8, 3);
            // the duplicated AAA could be anywhere in the A's from 6 to 13. CIEND is missing, so it matches the CIPOS.
            assertConfidenceIntervals(duplication, ci(0, 5), ci(0, 5));
        }

        @Test
        @DisplayName("An insertion with both length and position imprecise")
        void impreciseInsertion() {
            GenomicVariant insertion = convert("chrA 14 . T <INS> . . IMPRECISE;SVLEN=100;CILEN=-50,50;CIPOS=-10,10");
            assertVariant(insertion, 15, 14, 100);
            // svart: the CILEN of an insertion is the confidence interval of the length of the inserted sequence, which
            // does not move the end. svart has no confidence interval for the changeLength, so this is not kept.
            assertConfidenceIntervals(insertion, ci(-10, 10), ci(-10, 10));
            assertThat(insertion.isPrecise(), equalTo(false));
            // VCF 4.4
            assertThat(convert("chrA 14 . T <INS> . . IMPRECISE;SVLEN=100;CILEN=-50,50;CIPOS=-10,10;END=14"), equalTo(insertion));
        }

        @Test
        @DisplayName("A single breakend")
        void singleBreakend() {
            GenomicBreakendVariant breakend = (GenomicBreakendVariant) convert("chrA 14 . G .CCCCCCG . . EVENT=single_breakend");
            assertThat(breakend.eventId(), equalTo("single_breakend"));
            assertThat(breakend.right().contig(), equalTo(Contig.unknown()));
            // the inserted CCCCCC is joined before the G, so it is on the negative strand of the breakend
            assertThat(breakend.left().strand(), equalTo(Strand.NEGATIVE));
            assertThat(breakend.alt(), equalTo("GGGGGG"));
        }

        @ParameterizedTest
        @DisplayName("VCF 4.2 - 5.3 Encoding Structural Variants")
        @CsvSource(delimiter = '|', textBlock = """
                # record                                                                                                         | start    | end      | changeLength | CIPOS     | CIEND
                2      321682 . T <DEL>        6  PASS SVTYPE=DEL;END=321887;SVLEN=-205;CIPOS=-56,20;CIEND=-10,62                | 321683   | 321887   | -205         | -56,20    | -10,62
                2    14477084 . C <DEL:ME:ALU> 12 PASS SVTYPE=DEL;END=14477381;SVLEN=-297;CIPOS=-22,18;CIEND=-12,32              | 14477085 | 14477381 | -297         | -22,18    | -12,32
                3     9425916 . C <INS:ME:L1>  23 PASS SVTYPE=INS;END=9425916;SVLEN=6027;CIPOS=-16,22                            | 9425917  | 9425916  | 6027         | -16,22    | -16,22
                3    12665100 . A <DUP>        14 PASS SVTYPE=DUP;END=12686200;SVLEN=21100;CIPOS=-500,500;CIEND=-500,500         | 12665101 | 12686200 | 21100        | -500,500  | -500,500
                4    18665128 . T <DUP:TANDEM> 11 PASS SVTYPE=DUP;END=18665204;SVLEN=76;CIPOS=-10,10;CIEND=-10,10                | 18665129 | 18665204 | 76           | -10,10    | -10,10
                """)
        void vcf42Examples(String record, int start, int end, int changeLength, String ciPos, String ciEnd) {
            GenomicVariant variant = convert(record);
            assertVariant(variant, start, end, changeLength);
            String[] pos = ciPos.split(",");
            String[] cend = ciEnd.split(",");
            assertConfidenceIntervals(variant, ci(Integer.parseInt(pos[0]), Integer.parseInt(pos[1])), ci(Integer.parseInt(cend[0]), Integer.parseInt(cend[1])));
        }
    }

    /**
     * 5.4 Specifying complex rearrangements with breakends. The breakend notation is tested against these examples by
     * {@link VcfBreakendResolverTest}. These test the INFO fields read for them.
     */
    @Nested
    class SpecifyingComplexRearrangementsWithBreakends {

        @Test
        @DisplayName("5.4.3 Multiple mates: If a breakend has multiple mates these alternate adjacencies are treated as alternate alleles")
        void multipleMates() {
            String record = "13 123456 bnd_U C C[2:321682[,C[17:198983[ 6 PASS MATEID=bnd_V,bnd_Z";
            GenomicBreakendVariant first = (GenomicBreakendVariant) convert(record, 0).orElseThrow();
            GenomicBreakendVariant second = (GenomicBreakendVariant) convert(record, 1).orElseThrow();
            assertThat(first.right().contig().name() + " " + first.mateId(), equalTo("2 bnd_V"));
            assertThat(second.right().contig().name() + " " + second.mateId(), equalTo("17 bnd_Z"));
        }

        @ParameterizedTest
        @DisplayName("5.4.5 Telomeres: If the chromosome extends from position 1 to N, then the virtual telomeric breakends are at positions 0 and N+1.")
        @CsvSource(delimiter = '|', textBlock = """
                # record                                          | left is telomeric | right is telomeric
                1 0 bnd_X N .[13:123457[ 6 PASS MATEID=bnd_V       | true              | false
                13 123457 bnd_V A ]1:0]A 6 PASS MATEID=bnd_X       | false             | true
                """)
        void telomeres(String record, boolean leftIsTelomeric, boolean rightIsTelomeric) {
            GenomicBreakendVariant breakend = (GenomicBreakendVariant) convert(record);
            assertThat(breakend.left().isTelomeric(), equalTo(leftIsTelomeric));
            assertThat(breakend.right().isTelomeric(), equalTo(rightIsTelomeric));
        }

        @Test
        @DisplayName("5.4.8 Uncertainty around breakend location: The CIPOS tags describe the uncertainty around the positions of U and V.")
        void uncertaintyAroundBreakendLocation() {
            GenomicBreakendVariant bndV = (GenomicBreakendVariant) convert("2 321681 bnd_V T T]13:123462] 6 PASS MATEID=bnd_U;CIPOS=0,6");
            // the CIPOS is the uncertainty of this breakend. That of its mate is the CIPOS of the mate's own record, so
            // a missing CIEND is not assumed to match the CIPOS for a breakend.
            assertThat(bndV.left().coordinates().startConfidenceInterval(), equalTo(ci(0, 6)));
            assertThat(bndV.right().coordinates().startConfidenceInterval(), equalTo(ConfidenceInterval.precise()));
            GenomicBreakendVariant bndU = (GenomicBreakendVariant) convert("13 123456 bnd_U A A]2:321687] 6 PASS MATEID=bnd_V;CIPOS=0,6");
            assertThat(bndU.left().coordinates().startConfidenceInterval(), equalTo(ci(0, 6)));
        }

        @Test
        @DisplayName("5.4.9 Single breakends: Another possible reason for calling single breakends is an observed but unexplained change in copy number along a chromosome.")
        void singleBreakendsWithCopyNumberChange() {
            GenomicBreakendVariant bndX = (GenomicBreakendVariant) convert("3 12665 bnd_X A .A 6 PASS CIPOS=-50,50");
            assertThat(bndX.left().coordinates().startConfidenceInterval(), equalTo(ci(-50, 50)));
            assertThat(bndX.right().contig(), equalTo(Contig.unknown()));
            GenomicVariant duplication = convert("3 12665 . A <DUP> 14 PASS SVCLAIM=D;SVLEN=1021;CIPOS=-50,50;CIEND=-50,50");
            // SVCLAIM=D, so this is a copy number gain
            assertThat(((GenomicCopyNumberVariant) duplication).copyNumber(), equalTo(AlleleCopyNumber.of(2)));
            assertVariant(duplication, 12666, 13686, 1021);
            assertConfidenceIntervals(duplication, ci(-50, 50), ci(-50, 50));
            GenomicBreakendVariant bndY = (GenomicBreakendVariant) convert("3 13686 bnd_Y T T. 6 PASS CIPOS=-50,50");
            assertThat(bndY.left().coordinates().startConfidenceInterval(), equalTo(ci(-50, 50)));
            // VCF 4.2 - the same, with END in place of SVLEN. There is no SVCLAIM, so this is a duplication.
            GenomicVariant vcf42 = convert("3 12665 . A <DUP> 14 PASS SVTYPE=DUP;END=13686;CIPOS=-50,50;CIEND=-50,50");
            assertThat(vcf42, instanceOf(GenomicSymbolicVariant.class));
            assertThat(vcf42.coordinates(), equalTo(duplication.coordinates()));
            assertThat(vcf42.changeLength(), equalTo(duplication.changeLength()));
        }

        @Test
        @DisplayName("5.4.9 Single breakends: if an insertion is detected but only the first few base-pairs provided by overhanging reads could be assembled, then this inserted sequence can be provided on that line")
        void singleBreakendsWithInsertedSequence() {
            // TGC is joined before the A, so is the reverse complement on the negative strand of the breakend
            assertThat(convert("3 12665 bnd_X A .TGCA 6 PASS CIPOS=-50,50").alt(), equalTo("GCA"));
            assertThat(convert("3 13686 bnd_Y T TCC. 6 PASS CIPOS=-50,50").alt(), equalTo("CC"));
        }

        @Test
        @DisplayName("svart: 5.4.2 Large Insertions: a contig from the assembly file is not supported")
        void largeInsertionsFromAnAssemblyContig() {
            // "13 123456 bnd_U C C[<ctg1>:1[ 6 PASS MATEID=bnd_V". The contig <ctg1> is not in the GenomicAssembly.
            assertThrows(IllegalArgumentException.class, () -> convert("13 123456 bnd_U C C[<ctg1>:1[ 6 PASS MATEID=bnd_V"));
            // "In the special case of the complete insertion of a sequence between two base pairs, it is recommended to
            // use the shorthand notation", which is a symbolic allele of an unknown type and length
            GenomicVariant insertion = convert("13 123456 INS0 C <ctg1> 6 PASS .");
            assertThat(insertion, instanceOf(GenomicSymbolicVariant.class));
            assertVariant(insertion, 123457, 123456, 0);
        }
    }

    /**
     * 5.5 Representing unspecified alleles and REF-only blocks (gVCF)
     */
    @Nested
    class RepresentingUnspecifiedAllelesAndRefOnlyBlocks {

        @ParameterizedTest
        @DisplayName("the VCF specification allows to represent blocks of reference-only calls in a single record using the <*> allele")
        @CsvSource(delimiter = '|', textBlock = """
                1 4370 . G <*> . . END=4383
                1 4384 . C <*> . . END=4388
                1 4390 . C <*> . . END=4390
                """)
        void referenceBlocksAreNotVariants(String record) {
            assertThat(convert(record, 0), equalTo(Optional.empty()));
        }

        @Test
        @DisplayName("1 4389 . T TC,<*> 213.73 . .")
        void variantWithUnspecifiedAllele() {
            assertVariant(convert("1 4389 . T TC,<*> 213.73 . .", 0).orElseThrow(), 4390, 4389, 1);
            assertThat(convert("1 4389 . T TC,<*> 213.73 . .", 1), equalTo(Optional.empty()));
            assertVariant(convert("1 4396 . G C,<*> 0 . .", 0).orElseThrow(), 4396, 4396, 0);
        }

        @Test
        @DisplayName("To retain backwards compatibility with gVCF, the symbolic allele <NON_REF> should be treated as an alias of <*>")
        void nonRefIsAnAliasOfUnspecified() {
            assertThat(convert("1 4370 . G <NON_REF> . . END=4383", 0), equalTo(Optional.empty()));
            assertThat(convert("1 4389 . T TC,<NON_REF> . . .", 1), equalTo(Optional.empty()));
        }
    }

    /**
     * 5.6 Representing copy number variation
     */
    @Nested
    class RepresentingCopyNumberVariation {

        @Test
        @DisplayName("a region on chr1 from position 101 to 130 (both inclusive) with allele-specific copy numbers of 1 and 2 can be represented as follows: chr1 100 . T <CNV>,<CNV> . . SVLEN=30,30;CN=1,2 GT:CN 1/2:3")
        void alleleSpecificCopyNumbers() {
            String record = "chr1 100 . T <CNV>,<CNV> . . SVLEN=30,30;CN=1,2";
            GenomicCopyNumberVariant first = (GenomicCopyNumberVariant) convert(record, 0).orElseThrow();
            GenomicCopyNumberVariant second = (GenomicCopyNumberVariant) convert(record, 1).orElseThrow();
            assertVariant(first, 101, 130, 0);
            assertThat(first.copyNumber(), equalTo(AlleleCopyNumber.of(1)));
            assertThat(first.copyNumberChange(), equalTo(CopyNumberChange.NEUTRAL));
            assertVariant(second, 101, 130, 30);
            assertThat(second.copyNumber(), equalTo(AlleleCopyNumber.of(2)));
            assertThat(second.copyNumberChange(), equalTo(CopyNumberChange.GAIN));
            // VCF 4.4
            assertThat(convert("chr1 100 . T <CNV>,<CNV> . . END=130;SVLEN=30,30;CN=1,2", 1).orElseThrow(), equalTo(second));
        }

        @Test
        @DisplayName("If only total copy number is known, the copy number of the segment should be defined with a single <CNV> ALT allele with a missing INFO CN field: chr1 100 . T <CNV> . . SVLEN=30 GT:CN .:3")
        void onlyTotalCopyNumberIsKnown() {
            GenomicCopyNumberVariant variant = (GenomicCopyNumberVariant) convert("chr1 100 . T <CNV> . . SVLEN=30");
            assertVariant(variant, 101, 130, 0);
            // the total copy number is in the FORMAT CN of the sample, which is not read
            assertThat(variant.copyNumber().isKnown(), equalTo(false));
            assertThat(variant.copyNumberChange(), equalTo(CopyNumberChange.UNKNOWN));
        }

        @ParameterizedTest
        @DisplayName("<DEL> and <DUP> copy number (SVCLAIM=D) alleles should be treated as <CNV> alleles that implicitly define INFO CN=0 and CN=2, respectively.")
        @CsvSource(delimiter = '|', textBlock = """
                # ALT   | copy number | change
                <DEL>   | 0           | LOSS
                <DUP>   | 2           | GAIN
                """)
        void deletionAndDuplicationCopyNumberAlleles(String alt, int copyNumber, CopyNumberChange change) {
            GenomicCopyNumberVariant variant = (GenomicCopyNumberVariant) convert("chr1 100 . T " + alt + " . . SVLEN=30;SVCLAIM=D");
            GenomicCopyNumberVariant cnv = (GenomicCopyNumberVariant) convert("chr1 100 . T <CNV> . . SVLEN=30;CN=" + copyNumber);
            // the alt allele is kept, so that the record can be written as it was
            assertThat(variant.alt(), equalTo(alt));
            assertThat(variant.copyNumber(), equalTo(cnv.copyNumber()));
            assertThat(variant.copyNumberChange(), equalTo(change));
            assertThat(variant.coordinates(), equalTo(cnv.coordinates()));
            assertThat(variant.changeLength(), equalTo(cnv.changeLength()));
        }

        @Test
        @DisplayName("When the bounds of a copy number segment is not known precisely, this should be encoded in the CIPOS and CILEN INFO fields.")
        void impreciseSegment() {
            GenomicVariant variant = convert("chr1 100 . T <CNV> . . SVLEN=30;CN=0;CIPOS=-10,10;CILEN=-5,5");
            assertConfidenceIntervals(variant, ci(-10, 10), ci(-15, 15));
        }
    }

    /**
     * 5.7 Representing tandem repeats. The repeat fields are tested against these examples by
     * {@link VcfRepeatParserTest}.
     * <pre>
     * chr1 100 cnv_notation T <CNV:TR>,<CNV:TR> . . SVLEN=30,30;CN=3,0.9666;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12  GT:PS:CN 1|2:100:3.9666
     * chr1 117 precise_alt2 AG A . . GT:PS 0|1:100
     * chr1 130 precise_alt1 G GCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG . . GT:PS 1|0:100
     * </pre>
     */
    @Nested
    class RepresentingTandemRepeats {

        private static final String CNV_NOTATION = "chr1 100 cnv_notation T <CNV:TR>,<CNV:TR> . . SVLEN=30,30;CN=3,0.9666;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12";

        @Test
        @DisplayName("the reference genome contains a (CAG)10 repeat at positions 101 to 130 inclusive, the first allele expands this to (CAG)30 and the second allele is missing a G from the 6th repeat unit (CAG)5(CA)1(CAG)4")
        void cnvNotation() {
            GenomicRepeatVariant expanded = (GenomicRepeatVariant) convert(CNV_NOTATION, 0).orElseThrow();
            GenomicRepeatVariant contracted = (GenomicRepeatVariant) convert(CNV_NOTATION, 1).orElseThrow();
            assertVariant(expanded, 101, 130, 60);
            assertThat(expanded.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 30))));
            assertVariant(contracted, 101, 130, -1);
            assertThat(contracted.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 5), RepeatSequence.of("CA", 1), RepeatSequence.of("CAG", 4))));
            // VCF 4.4
            assertThat(convert("chr1 100 cnv_notation T <CNV:TR>,<CNV:TR> . . END=130;SVLEN=30,30;CN=3,0.9666;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12", 1).orElseThrow(), equalTo(contracted));
        }

        @Test
        @DisplayName("Both a <CNV:TR> and one or more non-symbolic records encoding the tandem repeat can be present.")
        void nonSymbolicRecords() {
            // the same changes as the <CNV:TR> alleles, as sequence variants
            GenomicVariant preciseAlt1 = convert("chr1 130 precise_alt1 G GCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG . .");
            assertThat(preciseAlt1, instanceOf(GenomicSequenceVariant.class));
            assertThat(preciseAlt1.changeLength(), equalTo(((GenomicRepeatVariant) convert(CNV_NOTATION, 0).orElseThrow()).changeLength()));
            GenomicVariant preciseAlt2 = convert("chr1 117 precise_alt2 AG A . .");
            assertVariant(preciseAlt2, 118, 118, -1);
        }

        @Test
        @DisplayName("The SVLEN of the <CNV:TR> is the length of the reference allele. It is not the length of the <CNV:TR> allele.")
        void svLenIsTheLengthOfTheReferenceAllele() {
            GenomicRepeatVariant expanded = (GenomicRepeatVariant) convert(CNV_NOTATION, 0).orElseThrow();
            assertThat(expanded.referenceLength(), equalTo(30));
            assertThat(expanded.alleleLength(), equalTo(90));
        }

        @Test
        @DisplayName("The SVLEN of the <CNV:TR> allele of a novel (with respect to the reference) tandem repeat should be 1.")
        void novelTandemRepeat() {
            // svart: this cannot be told apart from a repeat tract of one base, so it is read as one
            GenomicRepeatVariant novel = (GenomicRepeatVariant) convert("chr1 100 . T <CNV:TR> . . SVLEN=1;RUS=CAG;RUC=10");
            assertVariant(novel, 101, 101, 29);
        }

        @Test
        @DisplayName("When the length or number of repeat units in a repeat sequence cannot be determined precisely, CIRB and/or CIRUC can be used to define the bounds: chr1 100 . T <CNV:TR> . . SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,. GT ./.")
        void impreciseRepeatUnitCount() {
            GenomicRepeatVariant variant = (GenomicRepeatVariant) convert("chr1 100 . T <CNV:TR> . . SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,.");
            // "The confidence interval bounds are relative to the nominal value." "A missing upper bound indicates the
            // maximum length is not known."
            assertThat(variant.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 65, CountConfidenceInterval.unbounded(-15)))));
            assertThat(variant.isPrecise(), equalTo(false));
            // VCF 4.4
            assertThat(convert("chr1 100 . T <CNV:TR> . . END=130;SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,."), equalTo(variant));
        }

        @Test
        @DisplayName("a 10,000bp VNTRs domain repeated 5 times, each repeat 500bp longer than the previous can be encoded as follows: chr1 1000000 . T <CNV:TR> . . SVLEN=20000;CN=1.25;RUL=10000;RUC=5;RUB=10000,10500,11000,11500,12000 GT ./.")
        void variableNumberTandemRepeat() {
            GenomicRepeatVariant variant = (GenomicRepeatVariant) convert("chr1 1000000 . T <CNV:TR> . . SVLEN=20000;CN=1.25;RUL=10000;RUC=5;RUB=10000,10500,11000,11500,12000");
            assertVariant(variant, 1000001, 1020000, 30000);
            // svart: RUB is not read, so the length of the allele is that of 5 units of 10,000 bases
            assertThat(variant.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.ofUnitLength(10000, 5))));
            // VCF 4.4 gives END=20000, which is before the POS. SVLEN is used where both are present.
            assertThat(convert("chr1 1000000 . T <CNV:TR> . . END=20000;SVLEN=20000;CN=1.25;RUL=10000;RUC=5;RUB=10000,10500,11000,11500,12000"), equalTo(variant));
        }
    }
}
