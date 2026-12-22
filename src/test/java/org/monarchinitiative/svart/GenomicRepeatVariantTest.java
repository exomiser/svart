package org.monarchinitiative.svart;

import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import org.monarchinitiative.svart.sequence.RepeatAllele;
import org.monarchinitiative.svart.sequence.RepeatSequence;
import org.monarchinitiative.svart.sequence.VariantTrimmer;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.*;
import static org.junit.jupiter.api.Assertions.assertThrows;

/**
 * The examples here are taken from the tandem repeats section of the VCF 4.5 specification, where the reference
 * contains a (CAG)10 repeat at positions 101 to 130 inclusive. The first allele expands this to (CAG)30 and the second
 * is missing a G from the 6th repeat unit (CAG)5(CA)1(CAG)4:
 * <pre>
 * chr1 100 cnv_notation T {@literal <CNV:TR>,<CNV:TR>} . . SVLEN=30,30;CN=3,0.9666;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12
 * chr1 117 precise_alt2 AG A
 * chr1 130 precise_alt1 G GCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG
 * </pre>
 * The specification also describes these as a single record containing the sequence of the whole repeat tract, with a
 * REF of (CAG)10 and an ALT of (CAG)30,(CAG)5(CA)1(CAG)4. This is the 'resolved' form here.
 */
class GenomicRepeatVariantTest {

    private static RepeatSequence repeat(String unitSequence, int unitCount) {
        return RepeatSequence.of(unitSequence, unitCount);
    }

    private static final String CNV_TR = "<CNV:TR>";
    private static final String CAG_10 = "CAG".repeat(10);
    private static final String CAG_30 = "CAG".repeat(30);
    private static final String CAG_5_CA_1_CAG_4 = "CAG".repeat(5) + "CA" + "CAG".repeat(4);

    private static final RepeatAllele EXPANDED = RepeatAllele.of(repeat("CAG", 30));
    private static final RepeatAllele CONTRACTED = RepeatAllele.of(repeat("CAG", 5), repeat("CA", 1), repeat("CAG", 4));

    private final Contig chr1 = TestContig.of(1, 1000);
    // the reference repeat tract, without the padding base at position 100
    private final Coordinates referenceTract = Coordinates.oneBased(101, 130);
    private final Coordinates paddedReferenceTract = Coordinates.oneBased(100, 130);

    @Nested
    class Symbolic {

        private final GenomicRepeatVariant expansion = GenomicRepeatVariant.of(chr1, "cnv_notation", Strand.POSITIVE, referenceTract, "", CNV_TR, EXPANDED);
        private final GenomicRepeatVariant contraction = GenomicRepeatVariant.of(chr1, "cnv_notation", Strand.POSITIVE, referenceTract, "", CNV_TR, CONTRACTED);
        // as written in the VCF record, with the padding base
        private final GenomicRepeatVariant paddedExpansion = GenomicRepeatVariant.of(chr1, "cnv_notation", Strand.POSITIVE, paddedReferenceTract, "T", CNV_TR, EXPANDED);

        @Test
        void variantType() {
            assertThat(expansion.isSymbolic(), equalTo(true));
            assertThat(expansion.isBreakend(), equalTo(false));
            assertThat(expansion.variantType(), equalTo(VariantType.CNV_TR));
            assertThat(expansion.variantType().baseType(), equalTo(VariantType.REPEAT));
        }

        @Test
        void coordinatesAreThoseOfTheReferenceTract() {
            assertThat(expansion.start(), equalTo(101));
            assertThat(expansion.end(), equalTo(130));
            assertThat(expansion.length(), equalTo(30));
            // the VCF SVLEN of a <CNV:TR> is the length of the reference allele
            assertThat(expansion.referenceLength(), equalTo(30));
        }

        @Test
        void coordinatesIncludeThePaddingBaseWhenPresent() {
            assertThat(paddedExpansion.ref(), equalTo("T"));
            assertThat(paddedExpansion.start(), equalTo(100));
            assertThat(paddedExpansion.end(), equalTo(130));
            assertThat(paddedExpansion.length(), equalTo(31));
            assertThat(paddedExpansion.referenceLength(), equalTo(30));
        }

        @Test
        void changeLengthIsDerivedFromTheRepeatSequences() {
            // (CAG)30 = RB 90
            assertThat(expansion.alleleLength(), equalTo(90));
            assertThat(expansion.changeLength(), equalTo(60));
            assertThat(paddedExpansion.alleleLength(), equalTo(90));
            assertThat(paddedExpansion.changeLength(), equalTo(60));
            // (CAG)5(CA)1(CAG)4 = RB 15,2,12
            assertThat(contraction.alleleLength(), equalTo(29));
            assertThat(contraction.changeLength(), equalTo(-1));
        }

        @Test
        void referenceAllele() {
            GenomicRepeatVariant reference = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, "", CNV_TR, RepeatAllele.of(repeat("CAG", 10)));
            assertThat(reference.id(), equalTo(""));
            assertThat(reference.changeLength(), equalTo(0));
        }

        @Test
        void novelRepeatHasAnEmptyReferenceTract() {
            // a repeat inserted between positions 100 and 101
            RepeatAllele gaa12 = RepeatAllele.of(repeat("GAA", 12));
            GenomicRepeatVariant novel = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(101, 100), "", CNV_TR, gaa12);
            assertThat(novel.length(), equalTo(0));
            assertThat(novel.referenceLength(), equalTo(0));
            assertThat(novel.changeLength(), equalTo(36));

            GenomicRepeatVariant paddedNovel = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(100, 100), "T", CNV_TR, gaa12);
            assertThat(paddedNovel.length(), equalTo(1));
            assertThat(paddedNovel.referenceLength(), equalTo(0));
            assertThat(paddedNovel.changeLength(), equalTo(36));
        }

        @Test
        void impreciseRepeatCount() {
            // chr1 100 . T <CNV:TR> . . SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,.
            RepeatSequence atLeast50 = RepeatSequence.of("CAG", 65, CountConfidenceInterval.unbounded(-15));
            GenomicRepeatVariant instance = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, paddedReferenceTract, "T", CNV_TR, RepeatAllele.of(atLeast50));
            assertThat(instance.referenceLength(), equalTo(30));
            // the lengths are those of the most likely repeat count
            assertThat(instance.alleleLength(), equalTo(195));
            assertThat(instance.changeLength(), equalTo(165));
            // at least 50 units
            assertThat(instance.hasPreciseAlleleLength(), equalTo(false));
            assertThat(instance.minAlleleLength(), equalTo(150));
            assertThat(instance.minChangeLength(), equalTo(120));
            assertThat(instance.maxAlleleLength(), equalTo(CountConfidenceInterval.UNBOUNDED));
            assertThat(instance.maxChangeLength(), equalTo(CountConfidenceInterval.UNBOUNDED));

            GenomicRepeatVariant negative = instance.withStrand(Strand.NEGATIVE);
            assertThat(negative.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CTG", 65, CountConfidenceInterval.unbounded(-15)))));
            assertThat(negative.minChangeLength(), equalTo(120));
            assertThat(negative.maxChangeLength(), equalTo(CountConfidenceInterval.UNBOUNDED));
        }

        @Test
        void preciseUnitCountHasASingleChangeLength() {
            assertThat(expansion.hasPreciseAlleleLength(), equalTo(true));
            assertThat(expansion.minAlleleLength(), equalTo(expansion.alleleLength()));
            assertThat(expansion.maxAlleleLength(), equalTo(expansion.alleleLength()));
            assertThat(expansion.minChangeLength(), equalTo(60));
            assertThat(expansion.maxChangeLength(), equalTo(60));
        }

        @Test
        void boundedImpreciseUnitCount() {
            // between 8 and 14 units, most likely 12, so anything from a contraction to an expansion of the (CAG)10
            RepeatSequence cag12 = RepeatSequence.of("CAG", 12, CountConfidenceInterval.of(-4, 2));
            GenomicRepeatVariant instance = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, "", CNV_TR, RepeatAllele.of(cag12));
            assertThat(instance.hasPreciseAlleleLength(), equalTo(false));
            assertThat(instance.changeLength(), equalTo(6));
            assertThat(instance.minChangeLength(), equalTo(-6));
            assertThat(instance.maxChangeLength(), equalTo(12));
        }


        @ParameterizedTest
        @CsvSource({
                "<CNV:TR>, CNV_TR",
                "<STR30>,  STR",
        })
        void variantTypeIsThatOfTheSymbolicAllele(String alt, VariantType expected) {
            GenomicRepeatVariant instance = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, "", alt, EXPANDED);
            assertThat(instance.alt(), equalTo(alt));
            assertThat(instance.variantType(), equalTo(expected));
            assertThat(instance.variantType().baseType(), equalTo(VariantType.REPEAT));
        }

        @ParameterizedTest
        @ValueSource(strings = {"<DEL>", "<CNV>", "<BND>", "<INS>", "T[2:321682[", "T."})
        void rejectsASymbolicAlleleWhichIsNotARepeat(String alt) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> GenomicRepeatVariant.of(chr1, Strand.POSITIVE, paddedReferenceTract, "T", alt, EXPANDED));
            assertThat(exception.getMessage(), startsWith("Illegal repeat alt allele '" + alt + "'"));
        }

        @Test
        void rejectsARefLongerThanThePaddingBase() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, CAG_10, CNV_TR, EXPANDED));
            assertThat(exception.getMessage(), startsWith("Illegal ref allele '" + CAG_10 + "' for symbolic repeat allele <CNV:TR>"));
        }

        @Test
        void withStrand() {
            GenomicRepeatVariant positive = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, paddedReferenceTract, "T", CNV_TR, CONTRACTED);
            GenomicRepeatVariant negative = positive.withStrand(Strand.NEGATIVE);
            assertThat(negative.strand(), equalTo(Strand.NEGATIVE));
            assertThat(negative.start(), equalTo(871));
            assertThat(negative.end(), equalTo(901));
            assertThat(negative.ref(), equalTo("A"));
            assertThat(negative.alt(), equalTo(CNV_TR));
            assertThat(negative.repeatAllele(), equalTo(RepeatAllele.of(repeat("CTG", 4), repeat("TG", 1), repeat("CTG", 5))));
            assertThat(negative.length(), equalTo(positive.length()));
            assertThat(negative.referenceLength(), equalTo(positive.referenceLength()));
            assertThat(negative.changeLength(), equalTo(positive.changeLength()));

            assertThat(negative.withStrand(Strand.POSITIVE), equalTo(positive));
            assertThat(positive.toOppositeStrand(), equalTo(negative));
            assertThat(positive.withStrand(Strand.POSITIVE), sameInstance(positive));
        }

        @Test
        void withCoordinateSystem() {
            GenomicRepeatVariant zeroBased = expansion.withCoordinateSystem(CoordinateSystem.ZERO_BASED);
            assertThat(zeroBased.coordinateSystem(), equalTo(CoordinateSystem.ZERO_BASED));
            assertThat(zeroBased.start(), equalTo(100));
            assertThat(zeroBased.end(), equalTo(130));
            assertThat(zeroBased.length(), equalTo(30));
            assertThat(zeroBased.changeLength(), equalTo(60));
            assertThat(zeroBased.repeatAllele(), equalTo(expansion.repeatAllele()));

            assertThat(zeroBased.toOneBased(), equalTo(expansion));
            assertThat(expansion.withCoordinateSystem(CoordinateSystem.ONE_BASED), sameInstance(expansion));
        }

        @Test
        void trimmingRemovesThePaddingBase() {
            VariantTrimmer removing = VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.removingCommonBase());
            assertThat(removing.trimVariant(paddedExpansion), equalTo(expansion));
            assertThat(removing.trimVariant(expansion), sameInstance(expansion));
            // via the generic method
            assertThat(removing.trimVariant((GenomicVariant) paddedExpansion), equalTo(expansion));

            VariantTrimmer retaining = VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.retainingCommonBase());
            assertThat(retaining.trimVariant(paddedExpansion), sameInstance(paddedExpansion));
        }

        @Test
        void trimmingRemovesThePaddingBaseOnTheNegativeStrand() {
            VariantTrimmer removing = VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.removingCommonBase());
            GenomicRepeatVariant trimmed = removing.trimVariant(paddedExpansion.withStrand(Strand.NEGATIVE));
            assertThat(trimmed, equalTo(expansion.withStrand(Strand.NEGATIVE)));
            assertThat(trimmed.start(), equalTo(871));
            assertThat(trimmed.end(), equalTo(900));
            assertThat(trimmed.changeLength(), equalTo(60));
        }

        @Test
        void trimmingANovelRepeat() {
            VariantTrimmer removing = VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.removingCommonBase());
            GenomicRepeatVariant paddedNovel = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(100, 100), "T", CNV_TR, RepeatAllele.of(repeat("GAA", 12)));
            GenomicRepeatVariant trimmed = removing.trimVariant(paddedNovel);
            assertThat(trimmed.ref(), equalTo(""));
            assertThat(trimmed.start(), equalTo(101));
            assertThat(trimmed.end(), equalTo(100));
            assertThat(trimmed.changeLength(), equalTo(36));
        }
    }

    @Nested
    class Resolved {

        private final GenomicRepeatVariant expansion = GenomicRepeatVariant.of(chr1, "precise_alt1", Strand.POSITIVE, referenceTract, CAG_10, CAG_30, EXPANDED);
        private final GenomicRepeatVariant contraction = GenomicRepeatVariant.of(chr1, "precise_alt2", Strand.POSITIVE, referenceTract, CAG_10, CAG_5_CA_1_CAG_4, CONTRACTED);

        @Test
        void variantType() {
            assertThat(expansion.isSymbolic(), equalTo(false));
            assertThat(expansion.isBreakend(), equalTo(false));
            assertThat(expansion.variantType(), equalTo(VariantType.REPEAT));
        }

        @Test
        void coordinatesAreThoseOfTheReferenceTract() {
            assertThat(expansion.start(), equalTo(101));
            assertThat(expansion.end(), equalTo(130));
            assertThat(expansion.length(), equalTo(30));
            assertThat(expansion.referenceLength(), equalTo(30));
        }

        @Test
        void changeLengthIsThatOfTheAlleles() {
            assertThat(expansion.alleleLength(), equalTo(90));
            assertThat(expansion.changeLength(), equalTo(60));
            assertThat(contraction.alleleLength(), equalTo(29));
            assertThat(contraction.changeLength(), equalTo(-1));
        }

        @Test
        void changeLengthIsPreciseWhenTheSequenceIsKnown() {
            // the alt sequence is known, even if the repeat sequences describing it are imprecise
            RepeatAllele imprecise = RepeatAllele.of(RepeatSequence.of("CAG", 30, CountConfidenceInterval.unbounded(-5)));
            GenomicRepeatVariant instance = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, CAG_10, CAG_30, imprecise);
            assertThat(instance.hasPreciseAlleleLength(), equalTo(true));
            assertThat(instance.minAlleleLength(), equalTo(90));
            assertThat(instance.maxAlleleLength(), equalTo(90));
            assertThat(instance.minChangeLength(), equalTo(60));
            assertThat(instance.maxChangeLength(), equalTo(60));
            assertThat(contraction.minChangeLength(), equalTo(-1));
            assertThat(contraction.maxChangeLength(), equalTo(-1));
        }

        @Test
        void repeatSequencesNeedNotDescribeTheAlleleExactly() {
            // the contraction described without the interrupting CA unit - (CAG)10 is 30 bases, but the allele is 29
            GenomicRepeatVariant approximate = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, CAG_10, CAG_5_CA_1_CAG_4, RepeatAllele.of(repeat("CAG", 10)));
            assertThat(approximate.alleleLength(), equalTo(29));
            assertThat(approximate.changeLength(), equalTo(-1));
        }

        @Test
        void novelRepeatHasAnEmptyReferenceTract() {
            String gaa12 = "GAA".repeat(12);
            GenomicRepeatVariant novel = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(101, 100), "", gaa12, RepeatAllele.of(repeat("GAA", 12)));
            assertThat(novel.isSymbolic(), equalTo(false));
            assertThat(novel.length(), equalTo(0));
            assertThat(novel.changeLength(), equalTo(36));
        }

        @Test
        void completeLossOfTheRepeatHasAnEmptyAlt() {
            GenomicRepeatVariant loss = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, CAG_10, "", RepeatAllele.of(repeat("CAG", 0)));
            assertThat(loss.isSymbolic(), equalTo(false));
            assertThat(loss.alt(), equalTo(""));
            assertThat(loss.changeLength(), equalTo(-30));
        }

        @Test
        void rejectsARefWhichIsNotTheReferenceTract() {
            // the padding base alone is not the sequence of the tract
            Exception exception = assertThrows(IllegalArgumentException.class, () -> GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, "T", CAG_30, EXPANDED));
            assertThat(exception.getMessage(), startsWith("Ref allele length of 1 inconsistent with"));
        }

        @ParameterizedTest
        @ValueSource(strings = {"*", ".", "CAGXCAG", "CAG,CAGCAG"})
        void rejectsAnIllegalAlt(String alt) {
            assertThrows(IllegalArgumentException.class, () -> GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, CAG_10, alt, EXPANDED));
        }

        @Test
        void withStrand() {
            GenomicRepeatVariant negative = contraction.withStrand(Strand.NEGATIVE);
            assertThat(negative.strand(), equalTo(Strand.NEGATIVE));
            assertThat(negative.start(), equalTo(871));
            assertThat(negative.end(), equalTo(900));
            assertThat(negative.ref(), equalTo("CTG".repeat(10)));
            assertThat(negative.alt(), equalTo("CTG".repeat(4) + "TG" + "CTG".repeat(5)));
            assertThat(negative.repeatAllele(), equalTo(RepeatAllele.of(repeat("CTG", 4), repeat("TG", 1), repeat("CTG", 5))));
            assertThat(negative.changeLength(), equalTo(contraction.changeLength()));

            assertThat(negative.withStrand(Strand.POSITIVE), equalTo(contraction));
        }

        @Test
        void trimmingReturnsTheSameVariant() {
            // trimming the shared bases would leave only the inserted bases, which is no longer the whole repeat tract
            VariantTrimmer removing = VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.removingCommonBase());
            assertThat(removing.trimVariant(expansion), sameInstance(expansion));
            assertThat(removing.trimVariant((GenomicVariant) expansion), sameInstance(expansion));
        }
    }

    private final GenomicRepeatVariant symbolic = GenomicRepeatVariant.of(chr1, "cnv_notation", Strand.POSITIVE, referenceTract, "", CNV_TR, EXPANDED);
    private final GenomicRepeatVariant resolved = GenomicRepeatVariant.of(chr1, "precise_alt1", Strand.POSITIVE, referenceTract, CAG_10, CAG_30, EXPANDED);

    @Nested
    class Precision {

        private final Coordinates impreciseReferenceTract = Coordinates.oneBased(101, ConfidenceInterval.of(-5, 5), 130, ConfidenceInterval.of(-5, 5));
        private final RepeatAllele impreciseRepeats = RepeatAllele.of(RepeatSequence.of("CAG", 65, CountConfidenceInterval.unbounded(-15)));

        @ParameterizedTest
        @CsvSource({
                // precise coordinates, precise unit counts, hasPreciseAlleleLength, isPrecise
                "true,  true,  true,  true",
                "true,  false, false, false",
                "false, true,  true,  false",
                "false, false, false, false",
        })
        void symbolicIsPreciseWhenBothTheCoordinatesAndTheUnitCountsArePrecise(boolean preciseCoordinates, boolean preciseUnitCounts, boolean hasPreciseAlleleLength, boolean isPrecise) {
            Coordinates coordinates = preciseCoordinates ? referenceTract : impreciseReferenceTract;
            RepeatAllele repeats = preciseUnitCounts ? EXPANDED : impreciseRepeats;
            GenomicRepeatVariant instance = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, coordinates, "", CNV_TR, repeats);
            assertThat(instance.hasPreciseAlleleLength(), equalTo(hasPreciseAlleleLength));
            assertThat(instance.isPrecise(), equalTo(isPrecise));
            assertThat(instance.withStrand(Strand.NEGATIVE).isPrecise(), equalTo(isPrecise));
        }

        @Test
        void resolvedHasAPreciseAlleleLengthWhateverTheRepeatSequences() {
            GenomicRepeatVariant preciseRepeats = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, CAG_10, CAG_30, EXPANDED);
            assertThat(preciseRepeats.isSymbolic(), equalTo(false));
            assertThat(preciseRepeats.hasPreciseAlleleLength(), equalTo(true));
            assertThat(preciseRepeats.isPrecise(), equalTo(true));

            GenomicRepeatVariant impreciseRepeats = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, CAG_10, CAG_30, this.impreciseRepeats);
            assertThat(impreciseRepeats.hasPreciseAlleleLength(), equalTo(true));
            assertThat(impreciseRepeats.isPrecise(), equalTo(true));
        }
    }

    @Test
    void idIsNotPartOfEquality() {
        GenomicRepeatVariant other = GenomicRepeatVariant.of(chr1, "another_id", Strand.POSITIVE, referenceTract, "", CNV_TR, EXPANDED);
        assertThat(other, equalTo(symbolic));
        assertThat(other.hashCode(), equalTo(symbolic.hashCode()));
    }

    @Test
    void symbolicAndResolvedFormsAreNotEqual() {
        assertThat(symbolic.changeLength(), equalTo(resolved.changeLength()));
        assertThat(symbolic, not(equalTo(resolved)));
    }

    @Test
    void repeatSequencesArePartOfEquality() {
        GenomicRepeatVariant other = GenomicRepeatVariant.of(chr1, "cnv_notation", Strand.POSITIVE, referenceTract, "", CNV_TR, CONTRACTED);
        assertThat(other, not(equalTo(symbolic)));
    }

    @Test
    void rejectsNullInput() {
        assertThrows(NullPointerException.class, () -> GenomicRepeatVariant.of(null, Strand.POSITIVE, referenceTract, "", CNV_TR, EXPANDED));
        assertThrows(NullPointerException.class, () -> GenomicRepeatVariant.of(chr1, null, Strand.POSITIVE, referenceTract, "", CNV_TR, EXPANDED));
        assertThrows(NullPointerException.class, () -> GenomicRepeatVariant.of(chr1, null, referenceTract, "", CNV_TR, EXPANDED));
        assertThrows(NullPointerException.class, () -> GenomicRepeatVariant.of(chr1, Strand.POSITIVE, null, "", CNV_TR, EXPANDED));
        assertThrows(NullPointerException.class, () -> GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, null, CNV_TR, EXPANDED));
        assertThrows(NullPointerException.class, () -> GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, "", null, EXPANDED));
        assertThrows(NullPointerException.class, () -> GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, "", CNV_TR, null));
    }

    @Test
    void rejectsCoordinatesOffTheContig() {
        assertThrows(CoordinatesOutOfBoundsException.class, () -> GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(990, 1010), "", CNV_TR, EXPANDED));
    }

    @Test
    void comparesWithOtherVariants() {
        GenomicVariant snv = GenomicVariant.of(chr1, Strand.POSITIVE, CoordinateSystem.ONE_BASED, 50, "A", "T");
        assertThat(GenomicVariant.compare(snv, symbolic), lessThan(0));
        GenomicRepeatVariant contraction = GenomicRepeatVariant.of(chr1, Strand.POSITIVE, referenceTract, "", CNV_TR, CONTRACTED);
        // the contraction has the smaller changeLength
        assertThat(GenomicVariant.compare(contraction, symbolic), lessThan(0));
    }
}
