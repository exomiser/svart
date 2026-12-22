package org.monarchinitiative.svart;

/**
 * The direction of the change in copy number of a {@link GenomicCopyNumberVariant}, relative to the single copy of a
 * segment carried by a reference allele. This allows the dosage effect of a copy number allele to be determined
 * without knowing how VCF encodes it, for example:
 * <pre>
 * switch (copyNumberVariant.copyNumberChange()) {
 *     case LOSS -> ...
 *     case NEUTRAL -> ...
 *     case GAIN -> ...
 *     case UNKNOWN -> ...
 * }
 * </pre>
 *
 * @since 2.0.0
 */
public enum CopyNumberChange {
    /**
     * The allele has no copies of the segment.
     */
    LOSS,
    /**
     * The allele has a single copy of the segment, as does the reference.
     */
    NEUTRAL,
    /**
     * The allele has more than one copy of the segment.
     */
    GAIN,
    /**
     * The copy number of the allele is not known, or its confidence interval spans more than one of {@link #LOSS},
     * {@link #NEUTRAL} or {@link #GAIN}.
     */
    UNKNOWN
}
