package org.monarchinitiative.svart.sequence;

import org.junit.jupiter.api.Test;
import org.monarchinitiative.svart.CountConfidenceInterval;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.*;
import static org.junit.jupiter.api.Assertions.assertThrows;

/**
 * The examples here are taken from the tandem repeats section of the VCF 4.5 specification.
 */
class RepeatAlleleTest {

    // (CAG)5(CA)1(CAG)4 - the 6th CAG unit of a (CAG)10 is missing a G, RB=15,2,12
    private final RepeatAllele interrupted = RepeatAllele.of(RepeatSequence.of("CAG", 5), RepeatSequence.of("CA", 1), RepeatSequence.of("CAG", 4));

    @Test
    void repeatSequencesAreInOrder() {
        assertThat(interrupted.repeatSequences(), equalTo(List.of(RepeatSequence.of("CAG", 5), RepeatSequence.of("CA", 1), RepeatSequence.of("CAG", 4))));
    }

    @Test
    void lengthAndSequenceAreThoseOfAllTheRepeatSequences() {
        assertThat(interrupted.length(), equalTo(29));
        assertThat(interrupted.sequence(), equalTo("CAG".repeat(5) + "CA" + "CAG".repeat(4)));
        assertThat(interrupted.isPrecise(), equalTo(true));
        assertThat(interrupted.minLength(), equalTo(29));
        assertThat(interrupted.maxLength(), equalTo(29));
        assertThat(interrupted.toString(), equalTo("(CAG)5(CA)1(CAG)4"));
    }

    @Test
    void lengthRangeIsTheSumOfTheRepeatSequences() {
        // (CAG)28-33(CCG)7
        RepeatAllele instance = RepeatAllele.of(RepeatSequence.of("CAG", 30, CountConfidenceInterval.of(-2, 3)), RepeatSequence.of("CCG", 7));
        assertThat(instance.isPrecise(), equalTo(false));
        assertThat(instance.length(), equalTo(111));
        assertThat(instance.minLength(), equalTo(105));
        assertThat(instance.maxLength(), equalTo(120));
        assertThat(instance.toString(), equalTo("(CAG)30(-2, +3)(CCG)7"));
    }

    @Test
    void maxLengthIsUnboundedWhenAnyRepeatSequenceIsUnbounded() {
        RepeatAllele instance = RepeatAllele.of(RepeatSequence.of("CCG", 7), RepeatSequence.of("CAG", 50, CountConfidenceInterval.unbounded(0)), RepeatSequence.of("CAA", 2));
        assertThat(instance.length(), equalTo(177));
        assertThat(instance.minLength(), equalTo(177));
        assertThat(instance.maxLength(), equalTo(CountConfidenceInterval.UNBOUNDED));
    }

    @Test
    void sequenceOfAUnitKnownOnlyByLengthIsN() {
        RepeatAllele instance = RepeatAllele.of(RepeatSequence.of("CA", 2), RepeatSequence.ofUnitLength(3, 2));
        assertThat(instance.sequence(), equalTo("CACANNNNNN"));
    }

    @Test
    void reverseComplementReversesTheOrderOfTheRepeatSequences() {
        RepeatAllele reverseComplement = interrupted.reverseComplement();
        assertThat(reverseComplement, equalTo(RepeatAllele.of(RepeatSequence.of("CTG", 4), RepeatSequence.of("TG", 1), RepeatSequence.of("CTG", 5))));
        assertThat(reverseComplement.sequence(), equalTo(NucleotideSeq.reverseComplement(interrupted.sequence())));
        assertThat(reverseComplement.reverseComplement(), equalTo(interrupted));
    }

    @Test
    void orderIsPartOfEquality() {
        assertThat(RepeatAllele.of(RepeatSequence.of("CA", 1), RepeatSequence.of("CAG", 5), RepeatSequence.of("CAG", 4)), not(equalTo(interrupted)));
    }

    @Test
    void isUnchangedByTheListItWasMadeFrom() {
        List<RepeatSequence> repeatSequences = new ArrayList<>(List.of(RepeatSequence.of("CAG", 30)));
        RepeatAllele instance = RepeatAllele.of(repeatSequences);
        repeatSequences.add(RepeatSequence.of("CA", 1));
        assertThat(instance, equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 30))));
        assertThrows(UnsupportedOperationException.class, () -> instance.repeatSequences().add(RepeatSequence.of("CA", 1)));
    }

    @Test
    void requiresAtLeastOneRepeatSequence() {
        Exception exception = assertThrows(IllegalArgumentException.class, () -> RepeatAllele.of(List.of()));
        assertThat(exception.getMessage(), equalTo("A repeat allele requires at least one repeat sequence"));
    }

    @Test
    void rejectsNullInput() {
        assertThrows(NullPointerException.class, () -> RepeatAllele.of((List<RepeatSequence>) null));
        assertThrows(NullPointerException.class, () -> RepeatAllele.of(Arrays.asList(RepeatSequence.of("CAG", 30), null)));
        assertThrows(NullPointerException.class, () -> RepeatAllele.of(RepeatSequence.of("CAG", 30), (RepeatSequence) null));
        assertThrows(NullPointerException.class, () -> RepeatAllele.of((RepeatSequence) null));
    }
}
