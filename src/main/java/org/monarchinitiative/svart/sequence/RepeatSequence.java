package org.monarchinitiative.svart.sequence;

import org.monarchinitiative.svart.CountConfidenceInterval;
import org.monarchinitiative.svart.GenomicRepeatVariant;

import java.util.Objects;

/**
 * A repeat unit repeated a number of times, e.g. {@code (CAG)30}. One or more of these, in order, describe the
 * structure of the allele of a {@link GenomicRepeatVariant}. This follows the 'repeat sequence' of the tandem repeats
 * section of the VCF 4.4 and 4.5 specifications, where each is described by the INFO fields:
 * <ul>
 *     <li>RUS - the repeat unit sequence, here the {@link #unitSequence()}</li>
 *     <li>RUL - the repeat unit length, here the {@link #unitLength()}</li>
 *     <li>RUC - the repeat unit count, here the {@link #unitCount()}</li>
 *     <li>CIRUC - the confidence interval around the RUC, here the {@link #unitCountConfidenceInterval()}</li>
 *     <li>RB - the total number of bases, here the {@link #length()}</li>
 * </ul>
 * The unit is described by its sequence where this is known, as is usual for a short tandem repeat. Otherwise only its
 * length is given, as for a variable number tandem repeat (VNTR) with a long repeat unit. Use {@link #of} for the
 * first of these and {@link #ofUnitLength} for the second.
 * <p>
 * A {@link RepeatSequence} is <em>precise</em> when the number of repeat units is known exactly. When it is not, the
 * {@link #unitCount()} is the most likely count and the {@link #unitCountConfidenceInterval()} describes the
 * lowest and highest counts. The highest count may be unknown, in which case only the {@link #minUnitCount()} is
 * meaningful.
 *
 * @param unitSequence                the sequence of the repeat unit, e.g. CAG, or an empty string if only the
 *                                    unitLength is known. IUPAC ambiguity codes are permitted.
 * @param unitLength                  the number of bases in the repeat unit. This must be the length of the
 *                                    unitSequence when that is known.
 * @param unitCount                   the number of times the unit is repeated. For an imprecise repeat sequence this
 *                                    is the most likely count.
 * @param unitCountConfidenceInterval the confidence interval around the unitCount
 * @since 2.0.0
 */
public record RepeatSequence(String unitSequence, int unitLength, int unitCount, CountConfidenceInterval unitCountConfidenceInterval) {

    public RepeatSequence {
        Objects.requireNonNull(unitSequence, "unitSequence must not be null");
        Objects.requireNonNull(unitCountConfidenceInterval, "unitCountConfidenceInterval must not be null");
        requireIupacNucleotides(unitSequence);
        if (unitLength < 1) {
            throw new IllegalArgumentException("Illegal repeat unit length " + unitLength + ". A repeat unit must have at least one base");
        }
        if (!unitSequence.isEmpty() && unitSequence.length() != unitLength) {
            throw new IllegalArgumentException("Repeat unit length " + unitLength + " inconsistent with repeat unit sequence " + unitSequence);
        }
        if (unitCount < 0) {
            throw new IllegalArgumentException("Illegal repeat unit count " + unitCount + ". A repeat unit count cannot be negative");
        }
        if (unitCountConfidenceInterval.min(unitCount) < 0) {
            throw new IllegalArgumentException("Illegal repeat unit count confidence interval " + unitCountConfidenceInterval + " for a repeat unit count of " + unitCount + ". A repeat unit count cannot be negative");
        }
    }

    /**
     * @param unitSequence the sequence of the repeat unit, e.g. CAG. IUPAC ambiguity codes are permitted.
     * @param unitCount    the number of times the unit is repeated
     * @return a precise {@link RepeatSequence}
     */
    public static RepeatSequence of(String unitSequence, int unitCount) {
        return of(unitSequence, unitCount, CountConfidenceInterval.precise());
    }

    /**
     * @param unitSequence                the sequence of the repeat unit, e.g. CAG. IUPAC ambiguity codes are permitted.
     * @param unitCount                   the most likely number of times the unit is repeated
     * @param unitCountConfidenceInterval the confidence interval around the unitCount
     * @return a {@link RepeatSequence} which is imprecise unless the confidence interval is precise
     */
    public static RepeatSequence of(String unitSequence, int unitCount, CountConfidenceInterval unitCountConfidenceInterval) {
        Objects.requireNonNull(unitSequence, "unitSequence must not be null");
        if (unitSequence.isEmpty()) {
            throw new IllegalArgumentException("A repeat unit sequence must have at least one base");
        }
        return new RepeatSequence(unitSequence, unitSequence.length(), unitCount, unitCountConfidenceInterval);
    }

    /**
     * A {@link RepeatSequence} for a repeat unit where only the length is known, as is often the case for a VNTR.
     *
     * @param unitLength the number of bases in the repeat unit
     * @param unitCount  the number of times the unit is repeated
     * @return a precise {@link RepeatSequence} without a unit sequence
     */
    public static RepeatSequence ofUnitLength(int unitLength, int unitCount) {
        return ofUnitLength(unitLength, unitCount, CountConfidenceInterval.precise());
    }

    /**
     * A {@link RepeatSequence} for a repeat unit where only the length is known, as is often the case for a VNTR.
     *
     * @param unitLength                  the number of bases in the repeat unit
     * @param unitCount                   the most likely number of times the unit is repeated
     * @param unitCountConfidenceInterval the confidence interval around the unitCount
     * @return a {@link RepeatSequence} without a unit sequence, which is imprecise unless the confidence interval is precise
     */
    public static RepeatSequence ofUnitLength(int unitLength, int unitCount, CountConfidenceInterval unitCountConfidenceInterval) {
        return new RepeatSequence("", unitLength, unitCount, unitCountConfidenceInterval);
    }

    private static void requireIupacNucleotides(String unitSequence) {
        for (int i = 0; i < unitSequence.length(); i++) {
            if ("ACGTRYSWKMBDHVN".indexOf(Character.toUpperCase(unitSequence.charAt(i))) < 0) {
                throw new IllegalArgumentException("Illegal repeat unit sequence '" + unitSequence + "'. Only IUPAC nucleotide codes are permitted");
            }
        }
    }

    /**
     * @return true if the sequence of the repeat unit is known
     */
    public boolean hasUnitSequence() {
        return !unitSequence.isEmpty();
    }

    /**
     * @return true if the {@link #unitCount()} is known exactly
     */
    public boolean isPrecise() {
        return unitCountConfidenceInterval.isPrecise();
    }

    /**
     * @return the lowest number of times the unit is repeated
     */
    public int minUnitCount() {
        return unitCountConfidenceInterval.min(unitCount);
    }

    /**
     * @return the highest number of times the unit is repeated, or {@link CountConfidenceInterval#UNBOUNDED} if this
     * is not known
     */
    public int maxUnitCount() {
        return unitCountConfidenceInterval.max(unitCount);
    }

    /**
     * @return the total number of bases in this repeat sequence, given the {@link #unitCount()}. For an imprecise
     * {@link RepeatSequence} this is the most likely length.
     */
    public int length() {
        return Math.multiplyExact(unitLength, unitCount);
    }

    /**
     * @return the lowest total number of bases in this repeat sequence, given the {@link #minUnitCount()}
     */
    public int minLength() {
        return Math.multiplyExact(unitLength, minUnitCount());
    }

    /**
     * @return the highest total number of bases in this repeat sequence, given the {@link #maxUnitCount()}, or
     * {@link CountConfidenceInterval#UNBOUNDED} if this is not known
     */
    public int maxLength() {
        int maxUnitCount = maxUnitCount();
        return maxUnitCount == CountConfidenceInterval.UNBOUNDED ? CountConfidenceInterval.UNBOUNDED : Math.multiplyExact(unitLength, maxUnitCount);
    }

    /**
     * The sequence of the whole repeat, being the {@link #unitSequence()} repeated {@link #unitCount()} times. When
     * the sequence of the unit is not known this will consist of N bases.
     *
     * @return the sequence of the whole repeat, with the same number of bases as the {@link #length()}
     */
    public String sequence() {
        return hasUnitSequence() ? unitSequence.repeat(unitCount) : "N".repeat(length());
    }

    /**
     * @return this {@link RepeatSequence} on the opposite strand, with the unit sequence reverse complemented
     */
    public RepeatSequence reverseComplement() {
        return hasUnitSequence() ? new RepeatSequence(NucleotideSeq.reverseComplement(unitSequence), unitLength, unitCount, unitCountConfidenceInterval) : this;
    }

    /**
     * @return the repeat sequence in the form (CAG)30, or (10000)5 where the sequence of the unit is not known. An
     * imprecise count is followed by its confidence interval e.g. (CAG)65(-15, +.)
     */
    @Override
    public String toString() {
        return "(" + (hasUnitSequence() ? unitSequence : unitLength) + ")" + unitCount + unitCountConfidenceInterval;
    }
}
