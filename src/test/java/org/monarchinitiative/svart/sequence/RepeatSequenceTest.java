package org.monarchinitiative.svart.sequence;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import org.monarchinitiative.svart.CountConfidenceInterval;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.*;
import static org.junit.jupiter.api.Assertions.assertThrows;

class RepeatSequenceTest {

    @Test
    void precise() {
        RepeatSequence instance = RepeatSequence.of("CAG", 30);
        assertThat(instance.hasUnitSequence(), equalTo(true));
        assertThat(instance.unitLength(), equalTo(3));
        assertThat(instance.isPrecise(), equalTo(true));
        assertThat(instance.minUnitCount(), equalTo(30));
        assertThat(instance.maxUnitCount(), equalTo(30));
        assertThat(instance.length(), equalTo(90));
        assertThat(instance.minLength(), equalTo(90));
        assertThat(instance.maxLength(), equalTo(90));
        assertThat(instance.sequence(), equalTo("CAG".repeat(30)));
        assertThat(instance.toString(), equalTo("(CAG)30"));
    }

    /**
     * From the VCF 4.5 specification: "if a {@literal <CNV:TR>} allele sequence is (CAG)10(TG)7(CAGG)3, the RN for
     * that ALT allele would be 3, the RUS CAG,TG,CAGG, the RUL 3,2,4, the RUC 10,7,3 and the RB 30,14,12."
     */
    @ParameterizedTest
    @CsvSource({
            // RUS, RUC, RUL, RB
            "CAG,   10,  3,   30",
            "TG,    7,   2,   14",
            "CAGG,  3,   4,   12",
    })
    void vcfSpecificationExample(String rus, int ruc, int rul, int rb) {
        RepeatSequence instance = RepeatSequence.of(rus, ruc);
        assertThat(instance.unitLength(), equalTo(rul));
        assertThat(instance.length(), equalTo(rb));
        assertThat(instance.sequence().length(), equalTo(rb));
    }

    @Test
    void impreciseWithUnknownHighestCount() {
        // VCF RUS=CAG;RUC=65;CIRUC=-15,. - at least 50 repeat units, most likely 65
        RepeatSequence instance = RepeatSequence.of("CAG", 65, CountConfidenceInterval.unbounded(-15));
        assertThat(instance.isPrecise(), equalTo(false));
        assertThat(instance.unitCount(), equalTo(65));
        assertThat(instance.minUnitCount(), equalTo(50));
        assertThat(instance.maxUnitCount(), equalTo(CountConfidenceInterval.UNBOUNDED));
        // the length and sequence are those of the most likely count
        assertThat(instance.length(), equalTo(195));
        assertThat(instance.minLength(), equalTo(150));
        assertThat(instance.maxLength(), equalTo(CountConfidenceInterval.UNBOUNDED));
        assertThat(instance.sequence(), equalTo("CAG".repeat(65)));
        assertThat(instance.toString(), equalTo("(CAG)65(-15, +.)"));
    }

    @Test
    void impreciseWithBoundedCount() {
        RepeatSequence instance = RepeatSequence.of("GAA", 40, CountConfidenceInterval.of(-4, 6));
        assertThat(instance.isPrecise(), equalTo(false));
        assertThat(instance.minUnitCount(), equalTo(36));
        assertThat(instance.maxUnitCount(), equalTo(46));
        assertThat(instance.length(), equalTo(120));
        assertThat(instance.minLength(), equalTo(108));
        assertThat(instance.maxLength(), equalTo(138));
        assertThat(instance.toString(), equalTo("(GAA)40(-4, +6)"));
    }

    @Test
    void unitLengthOnly() {
        // VCF RUL=10000;RUC=5 - a VNTR
        RepeatSequence instance = RepeatSequence.ofUnitLength(10000, 5);
        assertThat(instance.unitSequence(), equalTo(""));
        assertThat(instance.hasUnitSequence(), equalTo(false));
        assertThat(instance.unitLength(), equalTo(10000));
        assertThat(instance.unitCount(), equalTo(5));
        assertThat(instance.isPrecise(), equalTo(true));
        assertThat(instance.length(), equalTo(50000));
        assertThat(instance.toString(), equalTo("(10000)5"));
        assertThat(instance.reverseComplement(), sameInstance(instance));
    }

    @Test
    void sequenceOfAnUnknownUnitIsAllN() {
        RepeatSequence instance = RepeatSequence.ofUnitLength(4, 3, CountConfidenceInterval.of(-1, 1));
        assertThat(instance.isPrecise(), equalTo(false));
        assertThat(instance.sequence(), equalTo("NNNNNNNNNNNN"));
    }

    @Test
    void aRepeatCountOfZero() {
        RepeatSequence instance = RepeatSequence.of("CAG", 0);
        assertThat(instance.length(), equalTo(0));
        assertThat(instance.sequence(), equalTo(""));
    }

    @ParameterizedTest
    @CsvSource({
            "CAG,   CTG",
            "CAGG,  CCTG",
            "A,     T",
            // IUPAC ambiguity codes
            "GCN,   NGC",
            "AARRG, CYYTT",
    })
    void reverseComplement(String unitSequence, String expected) {
        CountConfidenceInterval confidenceInterval = CountConfidenceInterval.of(-2, 3);
        RepeatSequence instance = RepeatSequence.of(unitSequence, 12, confidenceInterval);
        RepeatSequence inverted = instance.reverseComplement();
        assertThat(inverted, equalTo(RepeatSequence.of(expected, 12, confidenceInterval)));
        assertThat(inverted.reverseComplement(), equalTo(instance));
    }

    @Test
    void aUnitOfKnownLengthIsNotEqualToOneOfKnownSequence() {
        assertThat(RepeatSequence.of("CAG", 30), not(equalTo(RepeatSequence.ofUnitLength(3, 30))));
    }

    @Test
    void rejectsAUnitLengthWhichIsNotThatOfTheUnitSequence() {
        Exception exception = assertThrows(IllegalArgumentException.class, () -> new RepeatSequence("CAG", 4, 10, CountConfidenceInterval.precise()));
        assertThat(exception.getMessage(), equalTo("Repeat unit length 4 inconsistent with repeat unit sequence CAG"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "CAX", "CA.G", "CA*", "<CNV:TR>", "CAG,CA", "C AG"})
    void rejectsAnIllegalUnitSequence(String unitSequence) {
        assertThrows(IllegalArgumentException.class, () -> RepeatSequence.of(unitSequence, 10));
    }

    @Test
    void rejectsANegativeRepeatCount() {
        Exception exception = assertThrows(IllegalArgumentException.class, () -> RepeatSequence.of("CAG", -1));
        assertThat(exception.getMessage(), equalTo("Illegal repeat unit count -1. A repeat unit count cannot be negative"));
    }

    @Test
    void rejectsAConfidenceIntervalWithANegativeLowestCount() {
        Exception exception = assertThrows(IllegalArgumentException.class, () -> RepeatSequence.of("CAG", 10, CountConfidenceInterval.of(-15, 0)));
        assertThat(exception.getMessage(), equalTo("Illegal repeat unit count confidence interval (-15, +0) for a repeat unit count of 10. A repeat unit count cannot be negative"));
    }

    @ParameterizedTest
    @ValueSource(ints = {0, -1})
    void rejectsAnIllegalUnitLength(int unitLength) {
        assertThrows(IllegalArgumentException.class, () -> RepeatSequence.ofUnitLength(unitLength, 10));
    }

    @Test
    void rejectsNullInput() {
        assertThrows(NullPointerException.class, () -> RepeatSequence.of(null, 10));
        assertThrows(NullPointerException.class, () -> RepeatSequence.of("CAG", 10, null));
        assertThrows(NullPointerException.class, () -> RepeatSequence.ofUnitLength(3, 10, null));
    }
}
