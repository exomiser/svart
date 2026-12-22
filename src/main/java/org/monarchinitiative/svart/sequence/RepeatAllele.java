package org.monarchinitiative.svart.sequence;

import org.monarchinitiative.svart.CountConfidenceInterval;
import org.monarchinitiative.svart.GenomicRepeatVariant;

import java.util.ArrayList;
import java.util.List;
import java.util.Objects;
import java.util.function.ToIntFunction;

/**
 * The structure of a tandem repeat allele, being one or more {@link RepeatSequence} in order. This follows the tandem
 * repeats section of the VCF 4.4 and 4.5 specifications: "Each {@literal <CNV:TR>} allele consists of RN repeat
 * sequences each containing RUC repeat units with sequence RUS." For example the allele {@code (CAG)5(CA)1(CAG)4},
 * where the 6th CAG unit is missing a G, has three repeat sequences:
 * <pre>
 * RepeatAllele allele = RepeatAllele.of(RepeatSequence.of("CAG", 5), RepeatSequence.of("CA", 1), RepeatSequence.of("CAG", 4));
 * allele.length();   // 29
 * allele.sequence(); // CAGCAGCAGCAGCAGCACAGCAGCAGCAG
 * </pre>
 * Where the unit count of any of the repeat sequences is imprecise the {@link #length()} is the most likely length,
 * and the {@link #minLength()} and {@link #maxLength()} give the range.
 *
 * @param repeatSequences the repeat sequences of the allele, in order. There must be at least one. The number of these
 *                        is the VCF RN of the allele.
 * @see GenomicRepeatVariant
 * @since 2.0.0
 */
public record RepeatAllele(List<RepeatSequence> repeatSequences) {

    public RepeatAllele {
        Objects.requireNonNull(repeatSequences, "repeatSequences must not be null");
        // also checks for null elements
        repeatSequences = List.copyOf(repeatSequences);
        if (repeatSequences.isEmpty()) {
            throw new IllegalArgumentException("A repeat allele requires at least one repeat sequence");
        }
    }

    /**
     * @param first the first repeat sequence of the allele
     * @param rest  any further repeat sequences of the allele, in order
     * @return a {@link RepeatAllele} of the given repeat sequences
     */
    public static RepeatAllele of(RepeatSequence first, RepeatSequence... rest) {
        Objects.requireNonNull(first, "first must not be null");
        Objects.requireNonNull(rest, "rest must not be null");
        List<RepeatSequence> repeatSequences = new ArrayList<>(rest.length + 1);
        repeatSequences.add(first);
        repeatSequences.addAll(List.of(rest));
        return new RepeatAllele(repeatSequences);
    }

    /**
     * @param repeatSequences the repeat sequences of the allele, in order
     * @return a {@link RepeatAllele} of the given repeat sequences
     * @throws IllegalArgumentException if there are no repeat sequences
     */
    public static RepeatAllele of(List<RepeatSequence> repeatSequences) {
        return new RepeatAllele(repeatSequences);
    }

    /**
     * @return the number of bases in the allele, given the {@link RepeatSequence#unitCount()} of each repeat sequence
     */
    public int length() {
        return sumOf(RepeatSequence::length);
    }

    /**
     * @return the lowest number of bases in the allele, given the {@link RepeatSequence#minUnitCount()} of each repeat
     * sequence
     */
    public int minLength() {
        return sumOf(RepeatSequence::minLength);
    }

    /**
     * @return the highest number of bases in the allele, given the {@link RepeatSequence#maxUnitCount()} of each
     * repeat sequence, or {@link CountConfidenceInterval#UNBOUNDED} if this is not known for any of them
     */
    public int maxLength() {
        return sumOf(RepeatSequence::maxLength);
    }

    private int sumOf(ToIntFunction<RepeatSequence> lengthOf) {
        int sum = 0;
        for (RepeatSequence repeatSequence : repeatSequences) {
            int length = lengthOf.applyAsInt(repeatSequence);
            if (length == CountConfidenceInterval.UNBOUNDED) {
                return CountConfidenceInterval.UNBOUNDED;
            }
            sum = Math.addExact(sum, length);
        }
        return sum;
    }

    /**
     * @return true if the unit count of every repeat sequence is known exactly, in which case the {@link #length()},
     * {@link #minLength()} and {@link #maxLength()} are all the same
     */
    public boolean isPrecise() {
        for (RepeatSequence repeatSequence : repeatSequences) {
            if (!repeatSequence.isPrecise()) {
                return false;
            }
        }
        return true;
    }

    /**
     * The sequence of the allele, being the {@link RepeatSequence#sequence()} of each of the repeat sequences in order.
     * Units where only the length is known will consist of N bases.
     *
     * @return the sequence of the allele, with the same number of bases as the {@link #length()}
     */
    public String sequence() {
        StringBuilder sequence = new StringBuilder(length());
        for (RepeatSequence repeatSequence : repeatSequences) {
            sequence.append(repeatSequence.sequence());
        }
        return sequence.toString();
    }

    /**
     * @return this allele on the opposite strand, with the order of the repeat sequences reversed and each of these
     * reverse complemented
     */
    public RepeatAllele reverseComplement() {
        return new RepeatAllele(repeatSequences.reversed().stream().map(RepeatSequence::reverseComplement).toList());
    }

    /**
     * @return the allele in the form (CAG)5(CA)1(CAG)4, with the confidence interval of any imprecise unit count
     * following it e.g. (CAG)65(-15, +.)
     */
    @Override
    public String toString() {
        StringBuilder allele = new StringBuilder();
        for (RepeatSequence repeatSequence : repeatSequences) {
            allele.append(repeatSequence);
        }
        return allele.toString();
    }
}
