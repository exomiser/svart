package org.monarchinitiative.svart;

import java.util.Objects;

/**
 * The number of copies of a segment of the reference carried by an allele, as given by the VCF INFO CN field from VCF
 * 4.4, with its confidence interval (the VCF CICN). A reference allele carries a single copy of the segment, so that a
 * copy number of 0 is a loss of the segment, 1 is no change and 2 or more is a gain. This is <em>not</em> the total
 * copy number of the segment in a sample (the VCF FORMAT CN field), which depends on the genotype of the sample.
 * <p>
 * The copy number of an allele may not be known, as for a {@literal <CNV>} allele without an INFO CN, in which case
 * {@link #isKnown()} is false and the {@link #count()} is {@link #UNKNOWN_COUNT}. A copy number is a whole number, so a
 * fractional estimate, such as an INFO CN of 2.6, is read using {@link #ofEstimate(double)}. The VCF specification
 * defines INFO CN as a float and does not require it to be whole. For a germline sample a fraction is the uncertainty
 * of the estimate, which the confidence interval keeps. For a tumour or mosaic sample it may describe a mixture of
 * cells, which is only kept as the range of the confidence interval.
 *
 * @param count              the number of copies of the segment, or {@link #UNKNOWN_COUNT}
 * @param confidenceInterval the confidence interval around the count, relative to the count. This must be precise when
 *                           the count is not known.
 * @since 2.0.0
 */
public record AlleleCopyNumber(int count, CountConfidenceInterval confidenceInterval) {

    /**
     * The value of the {@link #count()} when this is not known.
     */
    public static final int UNKNOWN_COUNT = -1;

    private static final AlleleCopyNumber UNKNOWN = new AlleleCopyNumber(UNKNOWN_COUNT, CountConfidenceInterval.precise());

    public AlleleCopyNumber {
        Objects.requireNonNull(confidenceInterval, "confidenceInterval must not be null");
        if (count == UNKNOWN_COUNT) {
            if (!confidenceInterval.isPrecise()) {
                throw new IllegalArgumentException("Illegal copy number confidence interval " + confidenceInterval + " for an unknown copy number");
            }
        } else if (count < 0) {
            throw new IllegalArgumentException("Illegal copy number " + count + ". Must be zero or greater, or UNKNOWN_COUNT");
        } else if (confidenceInterval.min(count) < 0) {
            throw new IllegalArgumentException("Illegal copy number confidence interval " + confidenceInterval + " for copy number " + count + ". The lowest copy number must be zero or greater");
        }
    }

    /**
     * @return a copy number which is not known
     */
    public static AlleleCopyNumber unknown() {
        return UNKNOWN;
    }

    /**
     * @param count the number of copies of the segment, or {@link #UNKNOWN_COUNT}
     * @return a precise copy number
     */
    public static AlleleCopyNumber of(int count) {
        return count == UNKNOWN_COUNT ? UNKNOWN : new AlleleCopyNumber(count, CountConfidenceInterval.precise());
    }

    /**
     * @param count              the number of copies of the segment
     * @param confidenceInterval the confidence interval around the count, relative to the count
     * @return a copy number
     */
    public static AlleleCopyNumber of(int count, CountConfidenceInterval confidenceInterval) {
        return new AlleleCopyNumber(count, confidenceInterval);
    }

    /**
     * A copy number from a fractional estimate, such as an INFO CN of 2.6. This is rounded to the nearest whole number
     * with a confidence interval covering the whole numbers either side, so that 2.6 is 3 with a confidence interval
     * of (-1, +0), while 2.0 is a precise 2.
     *
     * @param copyNumber the estimated number of copies, zero or greater
     * @return the nearest copy number, with a confidence interval covering the estimate
     */
    public static AlleleCopyNumber ofEstimate(double copyNumber) {
        return ofEstimate(copyNumber, 0, 0);
    }

    /**
     * A copy number from a fractional estimate with a confidence interval, such as an INFO CN of 2.6 with a CICN of
     * -1,1. The estimate is rounded to the nearest whole number, and the bounds outwards to whole numbers, so that the
     * interval is never narrower than the one given. 2.6 with offsets of -1 and +1 is 3 with a confidence interval of
     * (-2, +1), i.e. from 1 to 4 copies. The lowest copy number is at least 0.
     *
     * @param copyNumber  the estimated number of copies, zero or greater
     * @param lowerOffset the offset of the lower bound from the estimate, zero or less
     * @param upperOffset the offset of the upper bound from the estimate, zero or greater, or
     *                    {@link Double#POSITIVE_INFINITY} where there is no upper bound
     * @return the nearest copy number, with a confidence interval covering the estimate and its bounds
     */
    public static AlleleCopyNumber ofEstimate(double copyNumber, double lowerOffset, double upperOffset) {
        if (!(copyNumber >= 0 && copyNumber <= Integer.MAX_VALUE)) {
            throw new IllegalArgumentException("Illegal copy number estimate " + copyNumber + ". Must be zero or greater");
        }
        if (!(lowerOffset <= 0) || !(upperOffset >= 0)) {
            throw new IllegalArgumentException("Illegal copy number confidence interval (" + lowerOffset + ", " + upperOffset + "). Must span 0");
        }
        int count = (int) Math.round(copyNumber);
        int min = Math.max(0, Math.min(count, (int) Math.floor(copyNumber + lowerOffset)));
        if (upperOffset == Double.POSITIVE_INFINITY) {
            return new AlleleCopyNumber(count, CountConfidenceInterval.unbounded(min - count));
        }
        int max = (int) Math.max(count, Math.min(Integer.MAX_VALUE, Math.ceil(copyNumber + upperOffset)));
        return new AlleleCopyNumber(count, CountConfidenceInterval.of(min - count, max - count));
    }

    /**
     * @return true if the copy number is known, even if imprecisely
     */
    public boolean isKnown() {
        return count != UNKNOWN_COUNT;
    }

    /**
     * @return true if the copy number is known exactly
     */
    public boolean isPrecise() {
        return isKnown() && confidenceInterval.isPrecise();
    }

    /**
     * @return the lowest copy number given the {@link #confidenceInterval()}, or 0 if the copy number is not known
     */
    public int min() {
        return isKnown() ? confidenceInterval.min(count) : 0;
    }

    /**
     * @return the highest copy number given the {@link #confidenceInterval()}, or
     * {@link CountConfidenceInterval#UNBOUNDED} if this, or the copy number, is not known
     */
    public int max() {
        return isKnown() ? confidenceInterval.max(count) : CountConfidenceInterval.UNBOUNDED;
    }

    /**
     * The direction of the change from the single copy of the segment carried by the reference allele. This is taken
     * from the whole of the {@link #confidenceInterval()}, so a copy number which may be either 1 or 2 is
     * {@link CopyNumberChange#UNKNOWN}. Use the {@link #count()} for the most likely copy number.
     *
     * @return {@link CopyNumberChange#LOSS} if the allele has no copies of the segment, {@link CopyNumberChange#GAIN}
     * if it has more than one, {@link CopyNumberChange#NEUTRAL} if it has exactly one, otherwise
     * {@link CopyNumberChange#UNKNOWN}
     */
    public CopyNumberChange change() {
        int min = min();
        int max = max();
        if (max == 0) {
            return CopyNumberChange.LOSS;
        }
        if (min > 1) {
            return CopyNumberChange.GAIN;
        }
        if (min == 1 && max == 1) {
            return CopyNumberChange.NEUTRAL;
        }
        return CopyNumberChange.UNKNOWN;
    }

    /**
     * @return the count and its confidence interval, e.g. {@code 3(-1, +0)}, or {@code .} if the copy number is not
     * known
     */
    @Override
    public String toString() {
        return isKnown() ? count + confidenceInterval.toString() : ".";
    }
}
