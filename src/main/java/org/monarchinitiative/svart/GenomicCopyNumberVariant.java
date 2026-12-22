package org.monarchinitiative.svart;

import org.monarchinitiative.svart.coordinates.CoordinatesFormat;
import org.monarchinitiative.svart.sequence.NucleotideSeq;

import java.util.Objects;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * A {@link GenomicVariant} describing the number of copies of a segment of the reference carried by an allele. This
 * follows the copy number section of the VCF 4.4 and 4.5 specifications, where a reference allele carries a single
 * copy of the segment, so that a copy number of 0 is a loss of the segment, 1 is no change and 2 or more is a gain.
 * <p>
 * The {@link #copyNumber()} is the {@link AlleleCopyNumber} of the allele (the VCF INFO CN field), <em>not</em> the
 * total copy number of the segment in a sample (the VCF FORMAT CN field), which depends on the genotype of the sample.
 * For example, a region from position 101 to 130 with allele copy numbers of 1 and 2 in a sample with a total copy
 * number of 3:
 * <pre>
 * #CHROM  POS  ID  REF  ALT          QUAL  FILTER  INFO                 FORMAT  sample
 * chr1    100  .   T    {@literal <CNV>,<CNV>}  .     .       SVLEN=30,30;CN=1,2   GT:CN   1/2:3
 * </pre>
 * The copy number of an allele may not be known. This is the case for a {@literal <CNV>} allele with no INFO CN, where
 * only the total copy number of each sample is known. Here the {@link #copyNumber()} is
 * {@link AlleleCopyNumber#unknown()}. Where the alt allele states the copy number, this is used when the copy number
 * is not otherwise given:
 * <ul>
 *     <li>{@literal <CNn>}, such as {@literal <CN0>} or {@literal <CN3>}, has a copy number of n.</li>
 *     <li>{@literal <CNV:LOSS>} has a copy number of 0 and {@literal <CNV:GAIN>} a copy number of at least 2. VCF 4.5
 *     states that "The presence of a subtype does not change either the copy number or breakpoint interpretation of a
 *     symbolic structural variant allele", so these are only used where the INFO CN is missing, as in files written by
 *     Canvas.</li>
 *     <li>{@literal <DEL>} has a copy number of 0 and {@literal <DUP>} a copy number of 2, including their subtypes
 *     such as {@literal <DEL:ME:ALU>} or {@literal <DUP:TANDEM>}.</li>
 * </ul>
 * The {@link #copyNumberChange()} gives the direction of the change as a {@link CopyNumberChange}. This is the simplest
 * way to determine the effect of the allele on the dosage of the segment.
 * <p>
 * A {@literal <DEL>} or {@literal <DUP>} alt allele describes either a change in the abundance of the segment or a
 * breakpoint, a deletion or tandem duplication of the sequence. In a VCF record the SVCLAIM field says which: VCF 4.5
 * states that "{@literal <DEL>} and {@literal <DUP>} copy number (SVCLAIM=D) alleles should be treated as
 * {@literal <CNV>} alleles that implicitly define INFO CN=0 and CN=2, respectively", while an SVCLAIM of J or DJ claims
 * a breakpoint. The kind of {@link GenomicVariant} records this meaning, so it does not need the SVCLAIM:
 * <ul>
 *     <li>a {@code GenomicCopyNumberVariant} with a {@literal <DEL>} or {@literal <DUP>} alt allele is a change in the
 *     abundance of the segment, i.e. an SVCLAIM of D. When created without a copy number, a {@literal <DEL>} has a
 *     copy number of 0 and a {@literal <DUP>} a copy number of 2. A given copy number must agree with the allele, so
 *     that of a {@literal <DEL>} must be a {@link CopyNumberChange#LOSS} and that of a {@literal <DUP>} a
 *     {@link CopyNumberChange#GAIN}, e.g. 3 copies.</li>
 *     <li>a {@link GenomicSymbolicVariant} with a {@literal <DEL>} or {@literal <DUP>} alt allele is a breakpoint,
 *     i.e. an SVCLAIM of J or DJ.</li>
 * </ul>
 * The factory methods of both kinds accept these alleles without an SVCLAIM, so the caller chooses the meaning by
 * choosing the kind. Before VCF 4.4 there was no SVCLAIM and the meaning of a {@literal <DEL>} or {@literal <DUP>}
 * allele was ambiguous, as was that of the {@literal <CNn>} and {@literal <CNV:LOSS>} alleles. The
 * {@link org.monarchinitiative.svart.vcf.VcfConverter#convertAllele} method makes a {@code GenomicCopyNumberVariant}
 * only for an SVCLAIM of D, and a {@link GenomicSymbolicVariant} otherwise, including where the SVCLAIM is missing.
 * <p>
 * The {@literal <CNV:TR>} tandem repeat allele is represented by a {@link GenomicRepeatVariant}.
 * <p>
 * As for a {@link GenomicSymbolicVariant}, the {@link #ref()} is either the VCF padding base, in which case the
 * {@link #coordinates()} include it, or it is empty and the coordinates are those of the segment. The
 * {@link #segmentLength()} is the VCF SVLEN. The {@link #changeLength()} is the number of bases gained or lost, being
 * {@code (copyNumber - 1) * segmentLength}, so that a copy number of 0 has the same changeLength as a {@literal <DEL>}
 * of the same segment.
 * <p>
 * As with the other kinds of {@link GenomicVariant} the {@link #id()} is not considered in {@link #equals(Object)} or
 * {@link #hashCode()}.
 *
 * @param contig                       the contig on which the segment is located
 * @param id                           an identifier for the variant, or an empty string
 * @param strand                       the strand of the coordinates
 * @param coordinates                  the coordinates of the segment on the reference, including the padding base if
 *                                     this is present in the ref allele
 * @param ref                          the padding base or an empty string
 * @param alt                          a symbolic copy number allele, such as {@literal <CNV>} or {@literal <CN0>}, or
 *                                     a {@literal <DEL>} or {@literal <DUP>}, which are then a change in the abundance
 *                                     of the segment (the VCF SVCLAIM of D)
 * @param copyNumber                   the number of copies of the segment carried by the allele, with its confidence
 *                                     interval (the VCF CICN). If this is {@link AlleleCopyNumber#unknown()}, the copy
 *                                     number stated by the alt allele, if any, is used.
 * @since 2.0.0
 */
public record GenomicCopyNumberVariant(Contig contig, String id, Strand strand, Coordinates coordinates, String ref, String alt, AlleleCopyNumber copyNumber) implements GenomicVariant {

    // <CN0>, <CN1>, <CN2>... as used by the 1000 Genomes project
    private static final Pattern NUMBERED_COPY_NUMBER_ALLELE = Pattern.compile("<CN(\\d+)>");

    public GenomicCopyNumberVariant {
        GenomicRegion.requireValid(contig, strand, coordinates);
        id = GenomicVariant.cacheId(Objects.requireNonNull(id, "id must not be null"));
        Objects.requireNonNull(ref, "ref must not be null");
        Objects.requireNonNull(alt, "alt must not be null");
        Objects.requireNonNull(copyNumber, "copyNumber must not be null");
        ref = GenomicVariant.validateRefAllele(ref);
        // this includes breakend and <CNV:TR> alleles, which are rejected here as they are not a type of CNV
        VariantType baseType = VariantType.isLargeSymbolic(alt) ? VariantType.parseType(alt).baseType() : VariantType.UNKNOWN;
        if (baseType != VariantType.CNV && baseType != VariantType.DEL && baseType != VariantType.DUP) {
            throw new IllegalArgumentException("Illegal copy number alt allele '" + alt + "'. A copy number allele must be a type of CNV such as <CNV> or <CN0>, or a <DEL> or <DUP> with an SVCLAIM of D");
        }
        if (ref.length() > 1) {
            throw new IllegalArgumentException("Illegal ref allele '" + ref + "' for copy number allele " + alt + ". Expected a single padding base or an empty ref");
        }
        if (!copyNumber.isKnown()) {
            copyNumber = statedCopyNumber(alt);
        }
        if (baseType == VariantType.DEL && copyNumber.change() != CopyNumberChange.LOSS || baseType == VariantType.DUP && copyNumber.change() != CopyNumberChange.GAIN) {
            throw new IllegalArgumentException("Illegal copy number " + copyNumber + " for " + alt + " allele. The copy number of a " + baseType + " must be a " + (baseType == VariantType.DEL ? CopyNumberChange.LOSS : CopyNumberChange.GAIN));
        }
        requireChangeLengthInRange(coordinates.length() - ref.length(), copyNumber);
    }

    // fail here rather than from changeLength() or maxChangeLength()
    private static void requireChangeLengthInRange(int segmentLength, AlleleCopyNumber copyNumber) {
        if (!copyNumber.isKnown()) {
            return;
        }
        int maxCopyNumber = copyNumber.confidenceInterval().isUnbounded() ? copyNumber.count() : copyNumber.max();
        try {
            Math.multiplyExact(maxCopyNumber - 1, segmentLength);
        } catch (ArithmeticException e) {
            throw new IllegalArgumentException("Copy number " + maxCopyNumber + " of a segment of " + segmentLength + " bases gives a changeLength greater than " + Integer.MAX_VALUE, e);
        }
    }

    /**
     * Creates a copy number variant with the copy number stated by the alt allele, otherwise with an unknown copy
     * number. A {@literal <CNn>} allele, such as {@literal <CN0>}, has a copy number of n, a {@literal <DEL>} or
     * {@literal <CNV:LOSS>} a copy number of 0, a {@literal <DUP>} a copy number of 2 and a {@literal <CNV:GAIN>} a
     * copy number of at least 2. A {@literal <DEL>} or {@literal <DUP>} copy number variant is a change in the
     * abundance of the segment, the VCF SVCLAIM of D.
     */
    public static GenomicCopyNumberVariant of(Contig contig, String id, Strand strand, Coordinates coordinates, String ref, String alt) {
        return new GenomicCopyNumberVariant(contig, id, strand, coordinates, ref, alt, AlleleCopyNumber.unknown());
    }

    /**
     * Creates a copy number variant. If the copy number is {@link AlleleCopyNumber#unknown()}, the copy number stated by
     * the alt allele, if any, is used.
     */
    public static GenomicCopyNumberVariant of(Contig contig, Strand strand, Coordinates coordinates, String ref, String alt, AlleleCopyNumber copyNumber) {
        return new GenomicCopyNumberVariant(contig, "", strand, coordinates, ref, alt, copyNumber);
    }

    /**
     * Creates a copy number variant. If the copy number is {@link AlleleCopyNumber#unknown()}, the copy number stated by
     * the alt allele, if any, is used.
     */
    public static GenomicCopyNumberVariant of(Contig contig, String id, Strand strand, Coordinates coordinates, String ref, String alt, AlleleCopyNumber copyNumber) {
        return new GenomicCopyNumberVariant(contig, id, strand, coordinates, ref, alt, copyNumber);
    }

    /**
     * The direction of the change in copy number from the single copy of the segment carried by the reference, as
     * given by {@link AlleleCopyNumber#change()}. This is the simplest way to determine the effect of the allele on the
     * dosage of the segment.
     *
     * @return {@link CopyNumberChange#LOSS}, {@link CopyNumberChange#NEUTRAL}, {@link CopyNumberChange#GAIN} or
     * {@link CopyNumberChange#UNKNOWN}
     */
    public CopyNumberChange copyNumberChange() {
        return copyNumber.change();
    }

    /**
     * The number of bases in the segment over which the copy number is defined. This is the VCF SVLEN. It differs from
     * the {@link #length()} only when the {@link #ref()} is a padding base.
     *
     * @return the length of the segment
     */
    public int segmentLength() {
        return length() - ref.length();
    }

    /**
     * The number of bases gained or lost by the allele, being {@code (copyNumber - 1) * segmentLength}. This is 0
     * when the copy number is not known, in which case the {@link #minChangeLength()} and {@link #maxChangeLength()}
     * give the possible range.
     *
     * @return the difference in length between the allele and the reference
     */
    @Override
    public int changeLength() {
        return copyNumber.isKnown() ? changeLength(copyNumber.count()) : 0;
    }

    /**
     * @return the change in length given the {@link AlleleCopyNumber#min()} of the {@link #copyNumber()}
     */
    public int minChangeLength() {
        return changeLength(copyNumber.min());
    }

    /**
     * @return the change in length given the {@link AlleleCopyNumber#max()} of the {@link #copyNumber()}, or
     * {@link CountConfidenceInterval#UNBOUNDED} if this is not known
     */
    public int maxChangeLength() {
        int maxCopyNumber = copyNumber.max();
        return maxCopyNumber == CountConfidenceInterval.UNBOUNDED ? CountConfidenceInterval.UNBOUNDED : changeLength(maxCopyNumber);
    }

    private int changeLength(int copyNumber) {
        return (copyNumber - 1) * segmentLength();
    }

    /**
     * As for a {@link GenomicRepeatVariant}, a {@link GenomicCopyNumberVariant} is precise only when both the
     * {@link #coordinates()} and the copy number are known exactly. Use {@link Coordinates#isPrecise()} or
     * {@link AlleleCopyNumber#isPrecise()} to test these separately.
     *
     * @return true if the {@link #coordinates()} and the {@link #copyNumber()} are precise
     */
    @Override
    public boolean isPrecise() {
        return coordinates.isPrecise() && copyNumber.isPrecise();
    }

    @Override
    public boolean isSymbolic() {
        return true;
    }

    @Override
    public boolean isBreakend() {
        return false;
    }

    /**
     * @return the type of the alt allele, such as {@link VariantType#CNV} or {@link VariantType#CN}. The
     * {@link VariantType#baseType()} is {@link VariantType#CNV}, or {@link VariantType#DEL} or {@link VariantType#DUP}
     * for these alleles with an SVCLAIM of D.
     */
    @Override
    public VariantType variantType() {
        return VariantType.parseType(alt);
    }

    @Override
    public GenomicCopyNumberVariant withStrand(Strand other) {
        if (this.strand == other) {
            return this;
        }
        return new GenomicCopyNumberVariant(contig, id, other, coordinates.invert(contig), NucleotideSeq.reverseComplement(ref), alt, copyNumber);
    }

    @Override
    public GenomicCopyNumberVariant withCoordinateSystem(CoordinateSystem coordinateSystem) {
        if (this.coordinates.coordinateSystem() == coordinateSystem) {
            return this;
        }
        return new GenomicCopyNumberVariant(contig, id, strand, coordinates.withCoordinateSystem(coordinateSystem), ref, alt, copyNumber);
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (!(o instanceof GenomicCopyNumberVariant that)) return false;
        return strand == that.strand && contig.equals(that.contig) && coordinates.equals(that.coordinates) && ref.equals(that.ref) && alt.equals(that.alt) && copyNumber.equals(that.copyNumber);
    }

    @Override
    public int hashCode() {
        return Objects.hash(contig, strand, coordinates, ref, alt, copyNumber);
    }

    @Override
    public String toString() {
        return "GenomicCopyNumberVariant{" +
               "contig=" + contigId() +
               ", id='" + id + '\'' +
               ", strand=" + strand +
               ", " + CoordinatesFormat.formatCoordinates(coordinates) +
               ", ref='" + ref + '\'' +
               ", alt='" + alt + '\'' +
               ", copyNumber=" + copyNumber +
               ", length=" + length() +
               ", changeLength=" + changeLength() +
               '}';
    }

    // The copy number stated by the alt allele itself, used when no copy number is given.
    private static AlleleCopyNumber statedCopyNumber(String alt) {
        VariantType variantType = VariantType.parseType(alt);
        // "<DEL> and <DUP> copy number (SVCLAIM=D) alleles should be treated as <CNV> alleles that implicitly define
        // INFO CN=0 and CN=2, respectively"
        if (variantType.baseType() == VariantType.DEL) {
            return AlleleCopyNumber.of(0);
        }
        if (variantType.baseType() == VariantType.DUP) {
            return AlleleCopyNumber.of(2);
        }
        return switch (variantType) {
            case CN -> numberedCopyNumber(alt);
            case CNV_LOSS -> AlleleCopyNumber.of(0);
            // at least two copies
            case CNV_GAIN -> AlleleCopyNumber.of(2, CountConfidenceInterval.unbounded(0));
            // LOH and COMPLEX describe the genotype rather than the copy number of an allele
            default -> AlleleCopyNumber.unknown();
        };
    }

    private static AlleleCopyNumber numberedCopyNumber(String alt) {
        Matcher matcher = NUMBERED_COPY_NUMBER_ALLELE.matcher(alt);
        if (matcher.matches()) {
            try {
                return AlleleCopyNumber.of(Integer.parseInt(matcher.group(1)));
            } catch (NumberFormatException e) {
                // too large to be a copy number, so treat it as unknown
            }
        }
        return AlleleCopyNumber.unknown();
    }
}
