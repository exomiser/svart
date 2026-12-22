package org.monarchinitiative.svart.sequence;

import org.monarchinitiative.svart.*;

import java.util.Objects;

import static org.monarchinitiative.svart.sequence.VariantTrimmer.BaseRetentionStrategy.REMOVING;
import static org.monarchinitiative.svart.sequence.VariantTrimmer.BaseRetentionStrategy.RETAINING;

/**
 * Utility class for trimming/minimising variants. There are multiple ways a variant can be trimmed, depending on the
 * source and use case. Svart is agnostic to which, if any trimming is applied, however it is generally recommended to
 * apply at least one type in order to correctly ascertain the {@link VariantType}.
 * <p>
 * VCF requires that the variant is "left-shifted" and retains the common prefix/suffix, whereas HGVS requires
 * that they be "right-shifted" and any common bases removed aka the <a href="https://varnomen.hgvs.org/recommendations/general/">3' rule</a> with any
 * common base being removed. These requirements are clearly at odds with each other. It is also the case that these
 * algorithms are "over-precise" for variants occurring in a repeated region which can lead to multiple representations
 * of the same variant. The NCBI's VOCA (see below) solves this by left-shifting and removing the common base (contrary
 * to both VCF and HGVS) before expanding the variant into the repeated region. This leads to a longer, but unambiguous
 * sequence change.
 * <p>
 * For more information of the reasons to trim and various methods of trimming, see these resources:
 * <p>
 * Multi-allelic sites <a href="https://macarthurlab.org/2014/04/28/converting-genetic-variants-to-their-minimal-representation">converting-genetic-variants-to-their-minimal-representation</a>
 * <p>
 * Normalisation
 * <p>
 * Normalisation is related to trimming, but is currently not supported by this library.
 * <p>
 * <a href="https://genome.sph.umich.edu/wiki/Variant_Normalization">VT Normalise</a> published as
 * <a href="https://doi.org/10.1093/bioinformatics/btv112">Unified representation of genetic variants</a> VCF-specific left-shifted algorithm
 * <p>
 * <a href="https://doi.org/10.1093/bioinformatics/btz856">SPDI: data model for variants and applications at NCBI</a> Variant OverCorrection Algorithm (VOCA) described in supplementary material
 * <p>
 * <a href="https://vrs.ga4gh.org/en/stable/impl-guide/normalization.html">GA4GH Variation Representation Specification - Normalisation</a> published as <a href="https://doi.org/10.1016/j.xgen.2021.100027">The GA4GH Variation Representation Specification (VRS): a computational framework for variation representation and federated identification.</a>
 *
 * @author Jules Jacobsen <j.jacobsen@qmul.ac.uk>
 */
public final class VariantTrimmer {

    // The built-in strategies are singletons, so the trimmers using them can be too.
    private static final VariantTrimmer LEFT_RETAINING = new VariantTrimmer(true, RETAINING);
    private static final VariantTrimmer LEFT_REMOVING = new VariantTrimmer(true, REMOVING);
    private static final VariantTrimmer RIGHT_RETAINING = new VariantTrimmer(false, RETAINING);
    private static final VariantTrimmer RIGHT_REMOVING = new VariantTrimmer(false, REMOVING);

    private static final String REF_STRING_CANNOT_BE_NULL = "REF string cannot be null";
    private static final String ALT_STRING_CANNOT_BE_NULL = "ALT string cannot be null";

    private final boolean leftShifting;
    private final BaseRetentionStrategy baseRetentionStrategy;

    private VariantTrimmer(boolean leftShifting, BaseRetentionStrategy baseRetentionStrategy) {
        this.leftShifting = leftShifting;
        this.baseRetentionStrategy = baseRetentionStrategy;
    }

    /**
     * Returns an instance of a {@link VariantTrimmer} which will "left-shift" any input variants. This should be used
     * on any multi-alleleic sites from a VCF along with {@link #retainingCommonBase()}. Variants to be further
     * processed by the VOCA should also use this method but choose {@link #removingCommonBase()} such that pure
     * insertions or deletions will have an empty ref/alt base once fully trimmed.
     * <p>
     * The returned trimmer will safely handle variants provided on either strand.
     *
     * @param baseRetentionStrategy Indicates how the trimmer will handle any common prefix or suffix between the REF and
     *                              ALT allele, once trimmed.
     * @return an instance of the trimmer which will "left-shift" any variants.
     */
    public static VariantTrimmer leftShiftingTrimmer(BaseRetentionStrategy baseRetentionStrategy) {
        Objects.requireNonNull(baseRetentionStrategy, "baseRetentionStrategy cannot be null");
        return switch (baseRetentionStrategy) {
            case RETAINING -> LEFT_RETAINING;
            case REMOVING -> LEFT_REMOVING;
        };
    }

    /**
     * Returns an instance of a {@link VariantTrimmer} which will "right-shift" any input variants. This should be used
     * for variants to be reported in HGVS along with {@link #removingCommonBase()}.
     * <p>
     * The returned trimmer will safely handle variants provided on either strand.
     *
     * @param baseRetentionStrategy Indicates how the trimmer will handle any common prefix or suffix between the REF and
     *                              ALT allele, once trimmed.
     * @return an instance of the trimmer which will "right-shift" any variants.
     */
    public static VariantTrimmer rightShiftingTrimmer(BaseRetentionStrategy baseRetentionStrategy) {
        Objects.requireNonNull(baseRetentionStrategy, "baseRetentionStrategy cannot be null");
        return switch (baseRetentionStrategy) {
            case RETAINING -> RIGHT_RETAINING;
            case REMOVING -> RIGHT_REMOVING;
        };
    }

    /**
     * Returns true if the trimmer can trim the given REF and ALT alleles.
     */
    public boolean canTrim(String ref, String alt) {
        return baseRetentionStrategy.canTrim(ref, alt);
    }

    /**
     * Trims the variant according to the shift direction and {@link BaseRetentionStrategy} of this trimmer. A
     * left-shift on the positive strand is a right-shift on the negative strand and vice versa, so this method
     * will safely handle variants provided on either strand.
     * <p>
     * Breakend alleles are returned unchanged. Large symbolic alleles e.g. {@code <DEL>} are returned unchanged when
     * {@link BaseRetentionStrategy#RETAINING}, or with the start incremented and an empty REF when
     * {@link BaseRetentionStrategy#REMOVING}.
     */
    public VariantPosition trim(Strand strand, int start, String ref, String alt) {
        return shiftsLeft(strand) ? baseRetentionStrategy.leftShift(start, ref, alt) : baseRetentionStrategy.rightShift(start, ref, alt);
    }

    private boolean shiftsLeft(Strand strand) {
        // left on the positive strand is right on the negative strand and vice versa
        return (strand == Strand.POSITIVE) == leftShifting;
    }

    /**
     * Trims the input {@link GenomicVariant} according to the type of trimmer this was called from. Fully trimmed
     * variants will be returned as input. Trimmable variants will have a new trimmed instance returned. A
     * {@link GenomicSymbolicVariant} is trimmed as described in {@link #trimVariant(GenomicSymbolicVariant)}, a
     * {@link GenomicBreakendVariant} as described in {@link #trimVariant(GenomicBreakendVariant)}, a
     * {@link GenomicRepeatVariant} as described in {@link #trimVariant(GenomicRepeatVariant)} and a
     * {@link GenomicCopyNumberVariant} as described in {@link #trimVariant(GenomicCopyNumberVariant)}.
     *
     * @param genomicVariant The variant to trim.
     * @return A trimmed {@link GenomicVariant}, trimmed according to the type of {@link VariantTrimmer} this was called
     * on.
     */
    public GenomicVariant trimVariant(GenomicVariant genomicVariant) {
        return switch (genomicVariant) {
            case GenomicSequenceVariant sequenceVariant -> trimVariant(sequenceVariant);
            case GenomicSymbolicVariant symbolicVariant -> trimVariant(symbolicVariant);
            case GenomicBreakendVariant breakendVariant -> trimVariant(breakendVariant);
            case GenomicRepeatVariant repeatVariant -> trimVariant(repeatVariant);
            case GenomicCopyNumberVariant copyNumberVariant -> trimVariant(copyNumberVariant);
        };
    }

    /**
     * Trims the input {@link GenomicSequenceVariant} according to the shift direction and
     * {@link BaseRetentionStrategy} of this trimmer. Bases common to the start and end of the ref and alt alleles are
     * removed and the start and end of the variant are altered to match. When
     * {@link BaseRetentionStrategy#RETAINING} a single common base is kept where an allele would otherwise be empty
     * (e.g. {@code AA, AAT -> A, AT}) and when {@link BaseRetentionStrategy#REMOVING} all common bases are removed
     * (e.g. {@code AA, AAT -> '', T}). A left-shift on the positive strand is a right-shift on the negative strand and
     * vice versa, so trimming a variant gives the same result on either strand.
     * <p>
     * The id, contig, strand and coordinate system of the input are kept. If the alleles cannot be trimmed the input is
     * returned.
     *
     * @param sequenceVariant The sequence variant to trim.
     * @return A {@link GenomicSequenceVariant}, trimmed according to the shift direction and
     * {@link BaseRetentionStrategy} of this trimmer.
     */
    public GenomicSequenceVariant trimVariant(GenomicSequenceVariant sequenceVariant) {
        // cache these here as these could be producing new strings from a CompactSequenceVariant
        String ref = sequenceVariant.ref();
        String alt = sequenceVariant.alt();
        if (canTrim(ref, alt)) {
            VariantPosition trimmed = trimTrimmable(sequenceVariant.strand(), sequenceVariant.start(), ref, alt);
            return GenomicSequenceVariant.of(sequenceVariant.contig(), sequenceVariant.id(), sequenceVariant.strand(), sequenceVariant.coordinateSystem(), trimmed.start(), trimmed.ref(), trimmed.alt());
        }
        return sequenceVariant;
    }

    /**
     * Trims the input {@link GenomicSymbolicVariant} according to the {@link BaseRetentionStrategy} of this trimmer. The
     * ref allele of a symbolic variant created from VCF is a padding base, located immediately before the variant on
     * the positive strand, which is not changed by the variant. When {@link BaseRetentionStrategy#REMOVING} a new
     * instance with an empty ref allele is returned, with the padding base removed from its coordinates. This is the
     * first base of a variant on the positive strand and the last base of a variant on the negative strand, so
     * trimming a variant gives the same result on either strand. The shift direction of this trimmer is not used. When
     * {@link BaseRetentionStrategy#RETAINING}, or if the ref allele is already empty, the input is returned.
     * <p>
     * The coordinates of a zero-length variant do not include a padding base, so only its ref allele is removed.
     *
     * @param symbolicVariant The symbolic variant to trim.
     * @return A {@link GenomicSymbolicVariant}, trimmed according to the {@link BaseRetentionStrategy} of this trimmer.
     */
    public GenomicSymbolicVariant trimVariant(GenomicSymbolicVariant symbolicVariant) {
        if (baseRetentionStrategy != REMOVING || symbolicVariant.ref().isEmpty()) {
            return symbolicVariant;
        }
        Coordinates coordinates = removePaddingBase(symbolicVariant);
        return GenomicSymbolicVariant.of(symbolicVariant.contig(), symbolicVariant.id(), symbolicVariant.strand(), coordinates, "", symbolicVariant.alt(), symbolicVariant.changeLength());
    }

    /**
     * Removes the VCF padding base from a symbolic {@link GenomicRepeatVariant} when this trimmer was created with the
     * {@link #removingCommonBase()} strategy. The coordinates are moved past the padding base so that they are those
     * of the reference repeat tract, and the ref allele becomes empty. The repeat sequences and the changeLength are
     * unaltered.
     * <p>
     * A {@link GenomicRepeatVariant} where the sequence is known is returned unchanged, as its ref and alt alleles are
     * the sequences of the whole repeat tract. Trimming the bases they share would leave only the inserted or deleted
     * bases, which is a {@link GenomicSequenceVariant}.
     *
     * @param repeatVariant The repeat variant to trim.
     * @return The repeat variant with any padding base removed, or the input variant if there is nothing to remove.
     * @since 2.0.0
     */
    public GenomicRepeatVariant trimVariant(GenomicRepeatVariant repeatVariant) {
        if (baseRetentionStrategy != REMOVING || !repeatVariant.isSymbolic() || repeatVariant.ref().isEmpty()) {
            return repeatVariant;
        }
        Coordinates coordinates = removePaddingBase(repeatVariant);
        return GenomicRepeatVariant.of(repeatVariant.contig(), repeatVariant.id(), repeatVariant.strand(), coordinates, "", repeatVariant.alt(), repeatVariant.repeatAllele());
    }

    /**
     * Removes the VCF padding base from a {@link GenomicCopyNumberVariant} when this trimmer was created with the
     * {@link #removingCommonBase()} strategy, in the same manner as {@link #trimVariant(GenomicSymbolicVariant)}. The
     * coordinates are moved past the padding base so that they are those of the segment, and the ref allele becomes
     * empty. The copy number and the changeLength are unaltered.
     *
     * @param copyNumberVariant The copy number variant to trim.
     * @return The copy number variant with any padding base removed, or the input variant if there is nothing to
     * remove.
     * @since 2.0.0
     */
    public GenomicCopyNumberVariant trimVariant(GenomicCopyNumberVariant copyNumberVariant) {
        if (baseRetentionStrategy != REMOVING || copyNumberVariant.ref().isEmpty()) {
            return copyNumberVariant;
        }
        Coordinates coordinates = removePaddingBase(copyNumberVariant);
        return GenomicCopyNumberVariant.of(copyNumberVariant.contig(), copyNumberVariant.id(), copyNumberVariant.strand(), coordinates, "", copyNumberVariant.alt(), copyNumberVariant.copyNumber());
    }

    // The padding base precedes the variant on the positive strand, so follows it on the negative strand.
    private static Coordinates removePaddingBase(GenomicVariant symbolicVariant) {
        Coordinates coordinates = symbolicVariant.coordinates();
        if (symbolicVariant.length() == 0) {
            return coordinates;
        }
        boolean positiveStrand = symbolicVariant.strand().isPositive();
        return coordinates.extend(positiveStrand ? -1 : 0, positiveStrand ? 0 : -1);
    }

    /**
     * Trims the input {@link GenomicBreakendVariant} according to the {@link BaseRetentionStrategy} of this trimmer. The
     * ref allele of a breakend variant created from VCF is a padding base which is not changed by the variant, so when
     * {@link BaseRetentionStrategy#REMOVING} a new instance with an empty ref allele is returned. The start and end of
     * this are those of the left breakend, i.e. the zero-length position of the break. The breakends and the inserted
     * sequence are not changed and the shift direction of this trimmer is not used. When
     * {@link BaseRetentionStrategy#RETAINING}, or if the ref allele is already empty, the input is returned.
     *
     * @param breakendVariant The breakend variant to trim.
     * @return A {@link GenomicBreakendVariant}, trimmed according to the {@link BaseRetentionStrategy} of this trimmer.
     */
    public GenomicBreakendVariant trimVariant(GenomicBreakendVariant breakendVariant) {
        if (baseRetentionStrategy == REMOVING && !breakendVariant.ref().isEmpty()) {
            return GenomicBreakendVariant.of(breakendVariant.eventId(), breakendVariant.left(), breakendVariant.right(), "", breakendVariant.alt());
        }
        return breakendVariant;
    }

    /**
     * Trims sequence alleles which are already known to be trimmable i.e. {@link #canTrim(String, String)} returned
     * true, skipping the symbolic and {@link BaseRetentionStrategy#cantTrim(String, String)} checks.
     */
    private VariantPosition trimTrimmable(Strand strand, int start, String ref, String alt) {
        return shiftsLeft(strand) ? baseRetentionStrategy.trimSuffixThenPrefix(start, ref, alt) : baseRetentionStrategy.trimPrefixThenSuffix(start, ref, alt);
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (!(o instanceof VariantTrimmer that)) return false;
        return leftShifting == that.leftShifting && baseRetentionStrategy.equals(that.baseRetentionStrategy);
    }

    @Override
    public int hashCode() {
        return Objects.hash(leftShifting, baseRetentionStrategy);
    }

    @Override
    public String toString() {
        return (leftShifting ? "LeftShiftingTrimmer" : "RightShiftingTrimmer") + "{" +
               "baseRetentionStrategy=" + baseRetentionStrategy +
               '}';
    }

    public static BaseRetentionStrategy retainingCommonBase() {
        return RETAINING;
    }

    public static BaseRetentionStrategy removingCommonBase() {
        return REMOVING;
    }

    public enum BaseRetentionStrategy {
        /**
         * Trims all common prefix and suffix bases, but retains a single common base where an allele would otherwise be
         * empty e.g. AA, AAT -> A, AT. Substitutions are fully trimmed e.g. CGAT, CGGT -> A, G. Combined with a
         * left-shifting trimmer this gives the VCF representation, with the anchor base preceding the event.
         */
        RETAINING {
            @Override
            boolean cantTrim(String ref, String alt) {
                return (ref.length() == 1 || alt.length() == 1) || VariantType.isSymbolic(alt);
            }

            @Override
            VariantPosition trimLargeSymbolic(int start, String ref, String alt) {
                return new VariantPosition(start, ref, alt);
            }

            @Override
            int findleftIndex(String ref, String alt) {
                int leftIdx = commonPrefixLength(ref, alt);
                // retain one base if either allele would otherwise be trimmed to empty
                return leftIdx > 0 && (leftIdx == ref.length() || leftIdx == alt.length()) ? leftIdx - 1 : leftIdx;
            }

            @Override
            int findRightIndex(String ref, String alt) {
                // always leave at least one base in each allele
                return commonSuffixLength(ref, alt, Math.min(ref.length(), alt.length()) - 1);
            }

            @Override
            public String toString() {
                return "RetainingCommonBase";
            }
        },

        /**
         * Trims all common prefix and suffix bases, so that pure insertions and deletions have an empty REF or ALT
         * allele e.g. AA, AAT -> '', T.
         * <p>
         * Combined with a left-shifting trimmer this prepares variants for VOCA normalisation. It can also be used to trim
         * the common sequence from fully normalised (VOCA) alleles to generate HGVS descriptions, or 3' changes, for a
         * genomic g. or c. sequence. Use a right-shifting trimmer for sequences on the forward strand and a left-shifting
         * trimmer for those on the reverse strand. The trim direction is always relative to the positive strand,
         * regardless of the strand the variant is provided on.
         */
        REMOVING {
            @Override
            boolean cantTrim(String ref, String alt) {
                return (ref.isEmpty() || alt.isEmpty()) || VariantType.isSymbolic(alt);
            }

            @Override
            VariantPosition trimLargeSymbolic(int start, String ref, String alt) {
                return new VariantPosition(ref.isEmpty() ? start : start + 1, "", alt);
            }

            @Override
            int findleftIndex(String ref, String alt) {
                int leftIdx = commonPrefixLength(ref, alt);
                // keep identical alleles anchored at their final position (they are trimmed to '', '' by the suffix trim)
                return leftIdx > 0 && leftIdx == ref.length() && leftIdx == alt.length() ? leftIdx - 1 : leftIdx;
            }

            @Override
            int findRightIndex(String ref, String alt) {
                return commonSuffixLength(ref, alt, Math.min(ref.length(), alt.length()));
            }

            @Override
            public String toString() {
                return "RemovingCommonBase";
            }
        };

        abstract boolean cantTrim(String ref, String alt);

        abstract int findleftIndex(String ref, String alt);

        abstract int findRightIndex(String ref, String alt);

        abstract VariantPosition trimLargeSymbolic(int start, String ref, String alt);

        public boolean canTrim(String ref, String alt) {
            Objects.requireNonNull(ref, REF_STRING_CANNOT_BE_NULL);
            Objects.requireNonNull(alt, ALT_STRING_CANNOT_BE_NULL);
            // cheap character comparisons first, before the potentially O(n) symbolic allele checks in cantTrim
            return (canRightTrim(ref, alt) || canLeftTrim(ref, alt)) && !cantTrim(ref, alt);
        }

        /**
         * This method will "left-shift" any input variants. It should be used on any multi-alleleic sites from a VCF along
         * with {@link VariantTrimmer#retainingCommonBase()}. Variants to be further processed by the VOCA should also use this method but
         * choose {@link VariantTrimmer#removingCommonBase()} such that pure insertions or deletions will have an empty ref/alt base once
         * fully trimmed.
         * <p>
         * <b>WARNING!! STRAND IS IMPORTANT! IT IS ASSUMED VARIANTS ARE PROVIDED ON THE POSITIVE STRAND.</b> The
         * {@link VariantTrimmer#trim(Strand, int, String, String)} and {@link VariantTrimmer#trimVariant(GenomicVariant)}
         * methods will safely handle strandedness.
         *
         * @return a left-shifted trimmed variant.
         */
        VariantPosition leftShift(int start, String ref, String alt) {
            Objects.requireNonNull(ref, REF_STRING_CANNOT_BE_NULL);
            Objects.requireNonNull(alt, ALT_STRING_CANNOT_BE_NULL);

            if (VariantType.isLargeSymbolic(alt)) {
                return trimLargeSymbolic(start, ref, alt);
            }

            if (cantTrim(ref, alt)) {
                return new VariantPosition(start, ref, alt);
            }
            // Can't do left alignment as have no reference seq and are assuming this has happened already.
            // Therefore check the sequence is first right trimmed, then left trimmed as per the wiki link above.
            return trimSuffixThenPrefix(start, ref, alt);
        }

        /**
         * This method will "right-shift" any input variants. It should be used for variants to be reported in HGVS along
         * with {@link VariantTrimmer#removingCommonBase()}.
         * <p>
         * <b>WARNING!! STRAND IS IMPORTANT! IT IS ASSUMED VARIANTS ARE PROVIDED ON THE POSITIVE STRAND.</b> The
         * {@link VariantTrimmer#trim(Strand, int, String, String)} and {@link VariantTrimmer#trimVariant(GenomicVariant)}
         * methods will safely handle strandedness.
         *
         * @return a right-shifted trimmed variant.
         */
        VariantPosition rightShift(int start, String ref, String alt) {
            Objects.requireNonNull(ref, REF_STRING_CANNOT_BE_NULL);
            Objects.requireNonNull(alt, ALT_STRING_CANNOT_BE_NULL);

            if (VariantType.isLargeSymbolic(alt)) {
                return trimLargeSymbolic(start, ref, alt);
            }

            if (cantTrim(ref, alt)) {
                return new VariantPosition(start, ref, alt);
            }
            return trimPrefixThenSuffix(start, ref, alt);
        }

        private VariantPosition trimSuffixThenPrefix(int start, String ref, String alt) {
            String trimRef = ref;
            String trimAlt = alt;
            // canLeft/RightTrim guards not needed here as commonPrefixLength and commonSuffixLength already return 0 when
            // the first or last characters differ or an allele is empty.
            // trim right side (suffix)
            int rightIdx = findRightIndex(trimRef, trimAlt);
            if (rightIdx > 0) {
                trimRef = trimRef.substring(0, trimRef.length() - rightIdx);
                trimAlt = trimAlt.substring(0, trimAlt.length() - rightIdx);
            }

            // trim left side (prefix)
            int trimStart = start;
            int leftIdx = findleftIndex(trimRef, trimAlt);
            if (leftIdx > 0) {
                trimStart += leftIdx;
                trimRef = trimRef.substring(leftIdx);
                trimAlt = trimAlt.substring(leftIdx);
            }
            return new VariantPosition(trimStart, trimRef, trimAlt);
        }

        private VariantPosition trimPrefixThenSuffix(int start, String ref, String alt) {
            String trimRef = ref;
            String trimAlt = alt;
            int trimStart = start;
            // canLeft/RightTrim guards not needed here as commonPrefixLength and commonSuffixLength already return 0 when
            // the first or last characters differ or an allele is empty.
            // trim left side (prefix)
            int leftIdx = findleftIndex(trimRef, trimAlt);
            if (leftIdx > 0) {
                trimStart += leftIdx;
                trimRef = trimRef.substring(leftIdx);
                trimAlt = trimAlt.substring(leftIdx);
            }
            // trim right side (suffix)
            int rightIdx = findRightIndex(trimRef, trimAlt);
            if (rightIdx > 0) {
                trimRef = trimRef.substring(0, trimRef.length() - rightIdx);
                trimAlt = trimAlt.substring(0, trimAlt.length() - rightIdx);
            }
            return new VariantPosition(trimStart, trimRef, trimAlt);
        }

        private boolean canRightTrim(String ref, String alt) {
            int refLength = ref.length();
            int altLength = alt.length();
            // alter 0 to 1 in order to change fully trimmed homomorphic sites from '' '' to 'A' 'A'
            return refLength > 0 && altLength > 0 && ref.charAt(refLength - 1) == alt.charAt(altLength - 1);
        }

        private boolean canLeftTrim(String ref, String alt) {
            // alter 0 to 1 in order to change fully trimmed homomorphic sites from '' '' to 'A' 'A'
            return !ref.isEmpty() && !alt.isEmpty() && ref.charAt(0) == alt.charAt(0);
        }

        /**
         * @return the number of leading characters common to both alleles.
         */
        private static int commonPrefixLength(String ref, String alt) {
            int limit = Math.min(ref.length(), alt.length());
            int i = 0;
            while (i < limit && ref.charAt(i) == alt.charAt(i)) {
                i++;
            }
            return i;
        }

        /**
         * @return the number of trailing characters common to both alleles, up to a maximum of limit.
         */
        private static int commonSuffixLength(String ref, String alt, int limit) {
            int refLast = ref.length() - 1;
            int altLast = alt.length() - 1;
            int i = 0;
            while (i < limit && ref.charAt(refLast - i) == alt.charAt(altLast - i)) {
                i++;
            }
            return i;
        }
    }

    /**
     * Simple data class to hold start, ref and alt values for a genomic variant. Should become an inline type in the
     * future.
     *
     * @author Jules Jacobsen <j.jacobsen@qmul.ac.uk>
     */
    public record VariantPosition(int start, String ref, String alt) {

        public VariantPosition {
            Objects.requireNonNull(ref, REF_STRING_CANNOT_BE_NULL);
            Objects.requireNonNull(alt, ALT_STRING_CANNOT_BE_NULL);
        }

        /**
         * Returns a simple triple containing the input values.
         *
         * @param start start position of the ref allele
         * @param ref   reference allele sequence
         * @param alt   alternate allele sequence
         * @return an exact representation of the input coordinates and sequence.
         */
        public static VariantPosition of(int start, String ref, String alt) {
            return new VariantPosition(start, ref, alt);
        }

        @Override
        public String toString() {
            return "VariantPosition{" +
                   "start=" + start +
                   ", ref='" + ref + '\'' +
                   ", alt='" + alt + '\'' +
                   '}';
        }
    }
}
