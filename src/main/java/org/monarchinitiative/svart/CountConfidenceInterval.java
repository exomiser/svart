package org.monarchinitiative.svart;

/**
 * A confidence interval around a count, such as the number of repeat units in a {@link GenomicRepeatVariant}. This
 * follows the VCF CIRUC field, which is defined in the same manner as CIPOS:
 * <p>
 * ##INFO=&lt;ID=CIRUC,Number=.,Type=Float,Description="Confidence interval around RUC"&gt;
 * <p>
 * The bounds are relative to the count, so the lower bound must be less than or equal to zero and the upper bound
 * greater than or equal to zero. Unlike a {@link ConfidenceInterval} around a position, which is always limited by the
 * length of the contig, the upper bound of a count may be unknown. This is the case when a repeat is known to have
 * <em>at least</em> a certain number of units, but the reads did not span the whole repeat. VCF writes this as a
 * missing upper bound, e.g. {@code RUC=65;CIRUC=-15,.} for a repeat with a most likely count of 65 and at least 50.
 *
 * @param lowerBound the difference between the lowest count and the count. This must be zero or negative.
 * @param upperBound the difference between the highest count and the count. This must be zero or positive, or
 *                   {@link #UNBOUNDED} when the highest count is not known.
 * @since 2.0.0
 */
public record CountConfidenceInterval(int lowerBound, int upperBound) {

    /**
     * The value of the {@link #upperBound()} when the highest count is not known.
     */
    public static final int UNBOUNDED = Integer.MAX_VALUE;

    private static final CountConfidenceInterval PRECISE = new CountConfidenceInterval(0, 0);

    public CountConfidenceInterval {
        if (lowerBound > 0 || upperBound < 0) {
            throw new IllegalArgumentException("'" + lowerBound + ", " + upperBound + "' CountConfidenceInterval must have negative lowerBound and positive upperBound");
        }
    }

    public static CountConfidenceInterval precise() {
        return PRECISE;
    }

    public static CountConfidenceInterval of(int lowerBound, int upperBound) {
        if (lowerBound == 0 && upperBound == 0) {
            return PRECISE;
        }
        return new CountConfidenceInterval(lowerBound, upperBound);
    }

    /**
     * A confidence interval where the highest count is not known, e.g. the VCF {@code CIRUC=-15,.}
     *
     * @param lowerBound the difference between the lowest count and the count. This must be zero or negative.
     * @return a confidence interval with no upper bound
     */
    public static CountConfidenceInterval unbounded(int lowerBound) {
        return new CountConfidenceInterval(lowerBound, UNBOUNDED);
    }

    public boolean isPrecise() {
        return lowerBound == 0 && upperBound == 0;
    }

    /**
     * @return true if the highest count is not known
     */
    public boolean isUnbounded() {
        return upperBound == UNBOUNDED;
    }

    /**
     * @param count the count this confidence interval is around
     * @return the lowest count
     */
    public int min(int count) {
        return count + lowerBound;
    }

    /**
     * @param count the count this confidence interval is around
     * @return the highest count, or {@link #UNBOUNDED} if this is not known
     */
    public int max(int count) {
        return isUnbounded() ? UNBOUNDED : Math.addExact(count, upperBound);
    }

    @Override
    public String toString() {
        return isPrecise() ? "" : "(-" + -lowerBound + ", +" + (isUnbounded() ? "." : upperBound) + ')';
    }
}
