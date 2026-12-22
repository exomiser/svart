package org.monarchinitiative.svart;

import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import org.monarchinitiative.svart.sequence.VariantTrimmer;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.*;
import static org.junit.jupiter.api.Assertions.assertThrows;

/**
 * The examples here are taken from the copy number section of the VCF 4.5 specification, describing a segment from
 * position 101 to 130 inclusive with allele copy numbers of 1 and 2, and the same segment where only the total copy
 * number of the sample is known:
 * <pre>
 * chr1 100 . T {@literal <CNV>,<CNV>} . . SVLEN=30,30;CN=1,2 GT:CN 1/2:3
 * chr1 100 . T {@literal <CNV>} . . SVLEN=30 GT:CN .:3
 * </pre>
 */
class GenomicCopyNumberVariantTest {

    private static final int UNBOUNDED = CountConfidenceInterval.UNBOUNDED;

    private final Contig chr1 = TestContig.of(1, 1000);
    // the segment, without the padding base at position 100
    private final Coordinates segment = Coordinates.oneBased(101, 130);

    private GenomicCopyNumberVariant cnv(String alt, int copyNumber) {
        return GenomicCopyNumberVariant.of(chr1, "", Strand.POSITIVE, segment, "", alt, AlleleCopyNumber.of(copyNumber));
    }

    private GenomicCopyNumberVariant cnv(String alt, int copyNumber, CountConfidenceInterval confidenceInterval) {
        return GenomicCopyNumberVariant.of(chr1, "", Strand.POSITIVE, segment, "", alt, AlleleCopyNumber.of(copyNumber, confidenceInterval));
    }

    @Nested
    class SpecificationExamples {

        @Test
        void alleleWithOneCopyIsNeutral() {
            GenomicCopyNumberVariant instance = cnv("<CNV>", 1);
            assertThat(instance.copyNumber(), equalTo(AlleleCopyNumber.of(1)));
            assertThat(instance.copyNumberChange(), equalTo(CopyNumberChange.NEUTRAL));
            assertThat(instance.changeLength(), equalTo(0));
            assertThat(instance.isPrecise(), equalTo(true));
        }

        @Test
        void alleleWithTwoCopiesIsGain() {
            GenomicCopyNumberVariant instance = cnv("<CNV>", 2);
            assertThat(instance.copyNumber(), equalTo(AlleleCopyNumber.of(2)));
            assertThat(instance.copyNumberChange(), equalTo(CopyNumberChange.GAIN));
            assertThat(instance.changeLength(), equalTo(30));
            assertThat(instance.isPrecise(), equalTo(true));
        }

        @Test
        void onlyTotalCopyNumberKnown() {
            GenomicCopyNumberVariant instance = GenomicCopyNumberVariant.of(chr1, "", Strand.POSITIVE, segment, "", "<CNV>");
            assertThat(instance.copyNumber(), equalTo(AlleleCopyNumber.unknown()));
            assertThat(instance.copyNumberChange(), equalTo(CopyNumberChange.UNKNOWN));
            assertThat(instance.changeLength(), equalTo(0));
            assertThat(instance.minChangeLength(), equalTo(-30));
            assertThat(instance.maxChangeLength(), equalTo(UNBOUNDED));
            assertThat(instance.isPrecise(), equalTo(false));
        }

        @Test
        void noCopiesHasTheChangeLengthOfDeletion() {
            GenomicCopyNumberVariant instance = cnv("<CNV>", 0);
            GenomicSymbolicVariant deletion = GenomicSymbolicVariant.of(chr1, "", Strand.POSITIVE, segment, "", "<DEL>", -30);
            assertThat(instance.copyNumberChange(), equalTo(CopyNumberChange.LOSS));
            assertThat(instance.changeLength(), equalTo(deletion.changeLength()));
        }
    }

    @ParameterizedTest
    @CsvSource({
            // copyNumber, CI lower, CI upper (. = unbounded), change, changeLength, minChangeLength, maxChangeLength
            // The copy numbers themselves are tested in AlleleCopyNumberTest
            "0,  0,  0,  LOSS,     -30, -30,  -30",
            "1,  0,  0,  NEUTRAL,    0,   0,    0",
            "2,  0,  0,  GAIN,      30,  30,   30",
            "5,  0,  0,  GAIN,     120, 120,  120",
            // a fractional copy number of 2.6, rounded with a confidence interval covering both whole numbers
            "3, -1,  0,  GAIN,      60,  30,   60",
            // the confidence interval spans more than one direction of change
            "2, -1,  0,  UNKNOWN,   30,   0,   30",
            "1, -1,  1,  UNKNOWN,    0, -30,   30",
            "0,  0,  1,  UNKNOWN,  -30, -30,    0",
            // at least 2 copies
            "2,  0,  .,  GAIN,      30,  30,   " + UNBOUNDED,
    })
    void changeLength(int copyNumber, int lower, String upper, CopyNumberChange expected, int changeLength, int minChangeLength, int maxChangeLength) {
        CountConfidenceInterval confidenceInterval = upper.equals(".") ? CountConfidenceInterval.unbounded(lower) : CountConfidenceInterval.of(lower, Integer.parseInt(upper));
        GenomicCopyNumberVariant instance = cnv("<CNV>", copyNumber, confidenceInterval);
        assertThat(instance.copyNumberChange(), equalTo(expected));
        assertThat(instance.changeLength(), equalTo(changeLength));
        assertThat(instance.minChangeLength(), equalTo(minChangeLength));
        assertThat(instance.maxChangeLength(), equalTo(maxChangeLength));
    }

    @ParameterizedTest
    @CsvSource({
            // alt, copyNumber, CI lower, CI upper (. = unbounded), change
            "<CN0>,         0,  0, 0, LOSS",
            "<CN1>,         1,  0, 0, NEUTRAL",
            "<CN3>,         3,  0, 0, GAIN",
            "<CNV:LOSS>,    0,  0, 0, LOSS",
            "<CNV:GAIN>,    2,  0, ., GAIN",
            // copy number <DEL> and <DUP>, with an SVCLAIM of D
            "<DEL>,         0,  0, 0, LOSS",
            "<DEL:ME:ALU>,  0,  0, 0, LOSS",
            "<DUP>,         2,  0, 0, GAIN",
            "<DUP:TANDEM>,  2,  0, 0, GAIN",
            // these describe the genotype rather than the copy number of an allele
            "<CNV:LOH>,    -1,  0, 0, UNKNOWN",
            "<CNV:COMPLEX>, -1, 0, 0, UNKNOWN",
            "<CNV>,        -1,  0, 0, UNKNOWN",
            "<CN>,         -1,  0, 0, UNKNOWN",
    })
    void copyNumberStatedByAlt(String alt, int copyNumber, int lower, String upper, CopyNumberChange change) {
        GenomicCopyNumberVariant instance = GenomicCopyNumberVariant.of(chr1, "", Strand.POSITIVE, segment, "", alt);
        CountConfidenceInterval expectedCi = upper.equals(".") ? CountConfidenceInterval.unbounded(lower) : CountConfidenceInterval.of(lower, Integer.parseInt(upper));
        assertThat(instance.copyNumber(), equalTo(AlleleCopyNumber.of(copyNumber, expectedCi)));
        assertThat(instance.copyNumberChange(), equalTo(change));
        assertThat(instance.variantType(), equalTo(VariantType.parseType(alt)));
    }

    @Test
    void duplicationMayHaveMoreThanTwoCopies() {
        assertThat(cnv("<DUP>", 3).copyNumber(), equalTo(AlleleCopyNumber.of(3)));
    }

    @Test
    void givenCopyNumberTakesPrecedenceOverAlt() {
        assertThat(cnv("<CN3>", 2).copyNumber(), equalTo(AlleleCopyNumber.of(2)));
    }

    @Test
    void paddingBaseIsNotPartOfSegment() {
        GenomicCopyNumberVariant instance = GenomicCopyNumberVariant.of(chr1, "", Strand.POSITIVE, Coordinates.oneBased(100, 130), "T", "<CNV>", AlleleCopyNumber.of(2));
        assertThat(instance.length(), equalTo(31));
        assertThat(instance.segmentLength(), equalTo(30));
        assertThat(instance.changeLength(), equalTo(30));
    }

    @Test
    void kind() {
        GenomicCopyNumberVariant instance = cnv("<CNV>", 2);
        assertThat(instance.isSymbolic(), equalTo(true));
        assertThat(instance.isBreakend(), equalTo(false));
        assertThat(instance.variantType(), equalTo(VariantType.CNV));
        assertThat(cnv("<CN0>", AlleleCopyNumber.UNKNOWN_COUNT).variantType(), equalTo(VariantType.CN));
    }

    @Test
    void imprecisePositionIsImprecise() {
        Coordinates imprecise = Coordinates.of(CoordinateSystem.ONE_BASED, 101, ConfidenceInterval.of(-5, 5), 130, ConfidenceInterval.of(-5, 5));
        GenomicCopyNumberVariant instance = GenomicCopyNumberVariant.of(chr1, "", Strand.POSITIVE, imprecise, "", "<CNV>", AlleleCopyNumber.of(2));
        assertThat(instance.copyNumber().isPrecise(), equalTo(true));
        assertThat(instance.isPrecise(), equalTo(false));
    }

    @Test
    void withStrand() {
        GenomicCopyNumberVariant instance = GenomicCopyNumberVariant.of(chr1, "id", Strand.POSITIVE, Coordinates.oneBased(100, 130), "T", "<CNV>", AlleleCopyNumber.of(3, CountConfidenceInterval.of(-1, 0)));
        GenomicCopyNumberVariant negative = instance.withStrand(Strand.NEGATIVE);
        assertThat(negative.strand(), equalTo(Strand.NEGATIVE));
        assertThat(negative.start(), equalTo(1000 - 130 + 1));
        assertThat(negative.end(), equalTo(1000 - 100 + 1));
        assertThat(negative.ref(), equalTo("A"));
        assertThat(negative.alt(), equalTo("<CNV>"));
        assertThat(negative.copyNumber(), equalTo(instance.copyNumber()));
        assertThat(negative.changeLength(), equalTo(instance.changeLength()));
        assertThat(negative.withStrand(Strand.POSITIVE), equalTo(instance));
    }

    @Test
    void withCoordinateSystem() {
        GenomicCopyNumberVariant instance = cnv("<CNV>", 2);
        GenomicCopyNumberVariant zeroBased = instance.withCoordinateSystem(CoordinateSystem.ZERO_BASED);
        assertThat(zeroBased.start(), equalTo(100));
        assertThat(zeroBased.end(), equalTo(130));
        assertThat(zeroBased.changeLength(), equalTo(30));
        assertThat(zeroBased.toOneBased(), equalTo(instance));
    }

    @Test
    void equalityIgnoresId() {
        GenomicCopyNumberVariant instance = cnv("<CNV>", 2);
        GenomicCopyNumberVariant withId = GenomicCopyNumberVariant.of(chr1, "cnv1", Strand.POSITIVE, segment, "", "<CNV>", AlleleCopyNumber.of(2));
        assertThat(withId, equalTo(instance));
        assertThat(withId.hashCode(), equalTo(instance.hashCode()));
        assertThat(cnv("<CNV>", 3), not(equalTo(instance)));
        assertThat(cnv("<CNV>", 2, CountConfidenceInterval.of(-1, 0)), not(equalTo(instance)));
    }

    @Test
    void trimmerRemovesPaddingBase() {
        GenomicCopyNumberVariant padded = GenomicCopyNumberVariant.of(chr1, "", Strand.POSITIVE, Coordinates.oneBased(100, 130), "T", "<CNV>", AlleleCopyNumber.of(2));
        VariantTrimmer removing = VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.removingCommonBase());
        GenomicVariant trimmed = removing.trimVariant((GenomicVariant) padded);
        assertThat(trimmed, equalTo(cnv("<CNV>", 2)));
        VariantTrimmer retaining = VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.retainingCommonBase());
        assertThat(retaining.trimVariant(padded), sameInstance(padded));
    }

    @Nested
    class Validation {

        @ParameterizedTest
        @ValueSource(strings = {"<INV>", "<INS>", "<CNV:TR>", "<STR12>", "<BND>", "T[2:321682[", "T", "*"})
        void rejectsNonCopyNumberAlt(String alt) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> cnv(alt, 2));
            assertThat(exception.getMessage(), equalTo("Illegal copy number alt allele '" + alt + "'. A copy number allele must be a type of CNV such as <CNV> or <CN0>, or a <DEL> or <DUP> with an SVCLAIM of D"));
        }

        @ParameterizedTest
        @CsvSource({
                "<DEL>, 1, 'Illegal copy number 1 for <DEL> allele. The copy number of a DEL must be a LOSS'",
                "<DUP>, 1, 'Illegal copy number 1 for <DUP> allele. The copy number of a DUP must be a GAIN'",
                "<DUP>, 0, 'Illegal copy number 0 for <DUP> allele. The copy number of a DUP must be a GAIN'",
        })
        void rejectsCopyNumberContradictingDeletionOrDuplication(String alt, int copyNumber, String message) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> cnv(alt, copyNumber));
            assertThat(exception.getMessage(), equalTo(message));
        }

        @Test
        void rejectsRefLongerThanPaddingBase() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> GenomicCopyNumberVariant.of(chr1, "", Strand.POSITIVE, Coordinates.oneBased(100, 130), "TC", "<CNV>", AlleleCopyNumber.of(2)));
            assertThat(exception.getMessage(), equalTo("Illegal ref allele 'TC' for copy number allele <CNV>. Expected a single padding base or an empty ref"));
        }

        @Test
        void rejectsChangeLengthOutOfRange() {
            Contig chr2 = TestContig.of(2, 200_000_000);
            Coordinates large = Coordinates.oneBased(1, 100_000_000);
            Exception exception = assertThrows(IllegalArgumentException.class, () -> GenomicCopyNumberVariant.of(chr2, "", Strand.POSITIVE, large, "", "<CNV>", AlleleCopyNumber.of(30)));
            assertThat(exception.getMessage(), equalTo("Copy number 30 of a segment of 100000000 bases gives a changeLength greater than 2147483647"));
        }

        @Test
        void genomicVariantFactoriesRejectCopyNumberAlleles() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> GenomicVariant.of(chr1, Strand.POSITIVE, segment, "", "<CNV>", 30));
            assertThat(exception.getMessage(), equalTo("Illegal copy number allele '<CNV>'. A copy number allele has a copy number and not a changeLength, use GenomicCopyNumberVariant.of"));
        }
    }
}
