package org.monarchinitiative.svart;

import org.monarchinitiative.svart.coordinates.CoordinatesFormat;
import org.monarchinitiative.svart.sequence.NucleotideSeq;
import org.monarchinitiative.svart.sequence.RepeatAllele;
import org.monarchinitiative.svart.sequence.RepeatSequence;

import java.util.Objects;

/**
 * A {@link GenomicVariant} describing the repeat structure of a tandem repeat allele, such as a short tandem repeat
 * (STR) expansion. The model follows the tandem repeats section of the VCF 4.4 and 4.5 specifications, where an allele
 * consists of one or more {@link RepeatSequence}, each being a repeat unit repeated a number of times. These are held
 * by the {@link #repeatAllele()}. For example the allele {@code (CAG)10(TG)7(CAGG)3} has three repeat sequences.
 * <p>
 * A {@link GenomicRepeatVariant} always describes the <em>whole</em> of the repeat tract and not the difference from
 * the reference. This makes it distinct from a {@link GenomicSequenceVariant} describing the same allele as an
 * insertion or deletion of bases somewhere within the tract. There are two forms, depending on whether the sequence of
 * the allele is known:
 * <ul>
 *     <li><b>Symbolic</b>, where the sequence is not known. The {@link #alt()} is a symbolic repeat allele, such as
 *     {@literal <CNV:TR>}, and {@link #isSymbolic()} is true. As for a {@link GenomicSymbolicVariant}, the
 *     {@link #ref()} is either the VCF padding base, in which case the {@link #coordinates()} include it, or it is
 *     empty and the coordinates are those of the reference repeat tract. The length of the allele is taken from the
 *     {@link #repeatAllele()}.</li>
 *     <li><b>Resolved</b>, where the sequence is known. The {@link #ref()} is the sequence of the reference repeat
 *     tract at the {@link #coordinates()} and the {@link #alt()} is the sequence of the whole allele. The
 *     {@link #repeatAllele()} describes the structure of the {@link #alt()}, but is not required to describe it
 *     exactly. For example a single base change within a repeat unit may be left out.</li>
 * </ul>
 * For example, given a reference with a {@code (CAG)10} repeat at the one-based positions 101 to 130, an expansion to
 * {@code (CAG)30} could be described in VCF as any of:
 * <pre>
 * #CHROM  POS  ID  REF          ALT          QUAL  FILTER  INFO
 * chr1    100  .   T            {@literal <CNV:TR>}     .     .       SVLEN=30;RUS=CAG;RUC=30
 * chr1    101  .   CAGCAG...x10 CAGCAG...x30 .     .       .
 * chr1    130  .   G            GCAGCAG..x20 .     .       .
 * </pre>
 * The first of these is the symbolic form and the second the resolved form, when given the repeat sequence
 * {@code (CAG)30}. The third only describes the inserted bases and is a {@link GenomicSequenceVariant}.
 * <p>
 * The {@link #repeatAllele()} is on the {@link #strand()} of the variant. The {@link #changeLength()} is the difference
 * between the length of the allele and the length of the reference repeat tract. Note that this is
 * <em>not</em> the VCF SVLEN, which for a {@literal <CNV:TR>} allele is the length of the reference repeat tract.
 * <p>
 * The number of repeat units may not be known exactly, for example where the reads do not span an expanded repeat. In
 * this case the {@link #changeLength()} is the most likely change and the {@link #minChangeLength()} and
 * {@link #maxChangeLength()} give the range. A repeat variant {@link #isPrecise()} only when both the
 * {@link #coordinates()} of the reference repeat tract and the length of the allele are known exactly.
 * <p>
 * As with the other kinds of {@link GenomicVariant} the {@link #id()} is not considered in {@link #equals(Object)} or
 * {@link #hashCode()}.
 *
 * @param contig          the contig on which the repeat tract is located
 * @param id              an identifier for the variant, or an empty string
 * @param strand          the strand of the coordinates, the alleles and the repeat sequences
 * @param coordinates     the coordinates of the repeat tract on the reference, including the padding base if this is
 *                        present in the ref allele of the symbolic form
 * @param ref             the padding base or an empty string for the symbolic form, otherwise the sequence of the
 *                        reference repeat tract
 * @param alt             a symbolic repeat allele, such as {@literal <CNV:TR>}, or the sequence of the whole allele
 * @param repeatAllele    the repeat sequences making up the allele, in order, on the given strand
 * @since 2.0.0
 */
public record GenomicRepeatVariant(Contig contig, String id, Strand strand, Coordinates coordinates, String ref, String alt, RepeatAllele repeatAllele) implements GenomicVariant {

    public GenomicRepeatVariant {
        GenomicRegion.requireValid(contig, strand, coordinates);
        id = GenomicVariant.cacheId(Objects.requireNonNull(id, "id must not be null"));
        Objects.requireNonNull(ref, "ref must not be null");
        Objects.requireNonNull(alt, "alt must not be null");
        Objects.requireNonNull(repeatAllele, "repeatAllele must not be null");
        ref = GenomicVariant.validateRefAllele(ref);
        // this includes breakend alleles, which are rejected here as they are not a type of repeat
        if (VariantType.isSymbolic(alt)) {
            if (VariantType.parseType(alt).baseType() != VariantType.REPEAT) {
                throw new IllegalArgumentException("Illegal repeat alt allele '" + alt + "'. A symbolic repeat allele must be a type of " + VariantType.REPEAT + " such as <CNV:TR>");
            }
            if (ref.length() > 1) {
                throw new IllegalArgumentException("Illegal ref allele '" + ref + "' for symbolic repeat allele " + alt + ". Expected a single padding base or an empty ref");
            }
        } else {
            if (VariantType.isMissing(alt) || VariantType.isMissingUpstreamDeletion(alt)) {
                throw new IllegalArgumentException("Illegal repeat alt allele '" + alt + "'");
            }
            alt = GenomicVariant.validateAltAllele(alt);
            if (ref.length() != coordinates.length()) {
                throw new IllegalArgumentException("Ref allele length of " + ref.length() + " inconsistent with " + coordinates + " (length " + coordinates.length() + "). The ref allele of a resolved repeat variant must be the sequence of the reference repeat tract");
            }
        }
    }

    public static GenomicRepeatVariant of(Contig contig, Strand strand, Coordinates coordinates, String ref, String alt, RepeatAllele repeatAllele) {
        return new GenomicRepeatVariant(contig, "", strand, coordinates, ref, alt, repeatAllele);
    }

    public static GenomicRepeatVariant of(Contig contig, String id, Strand strand, Coordinates coordinates, String ref, String alt, RepeatAllele repeatAllele) {
        return new GenomicRepeatVariant(contig, id, strand, coordinates, ref, alt, repeatAllele);
    }

    /**
     * @return true if the sequence of the allele is not known and the {@link #alt()} is a symbolic repeat allele such
     * as {@literal <CNV:TR>}
     */
    @Override
    public boolean isSymbolic() {
        return VariantType.isLargeSymbolic(alt);
    }

    /**
     * The number of bases in the reference repeat tract. This is the equivalent of the VCF SVLEN of a
     * {@literal <CNV:TR>} allele. It differs from the {@link #length()} only when this is a symbolic allele with a
     * padding base.
     *
     * @return the length of the reference repeat tract
     */
    public int referenceLength() {
        return isSymbolic() ? length() - ref.length() : ref.length();
    }

    /**
     * The number of bases in the allele. This is the length of the {@link #alt()} when the sequence is known, otherwise
     * it is the length of the {@link #repeatAllele()}. Where the unit count of any of its repeat sequences is imprecise
     * this is the most likely length, with the range being given by the {@link #minAlleleLength()} and
     * {@link #maxAlleleLength()}.
     *
     * @return the length of the repeat allele
     */
    public int alleleLength() {
        return isSymbolic() ? repeatAllele.length() : alt.length();
    }

    /**
     * The lowest number of bases in the allele, given the lowest unit count of each of the repeat sequences of the
     * {@link #repeatAllele()}. This is the same as the {@link #alleleLength()} when the sequence is known or all the
     * repeat sequences are precise.
     *
     * @return the lowest length of the repeat allele
     */
    public int minAlleleLength() {
        return isSymbolic() ? repeatAllele.minLength() : alt.length();
    }

    /**
     * The highest number of bases in the allele, given the highest unit count of each of the repeat sequences of the
     * {@link #repeatAllele()}. This is the same as the {@link #alleleLength()} when the sequence is known or all the
     * repeat sequences are precise.
     *
     * @return the highest length of the repeat allele, or {@link CountConfidenceInterval#UNBOUNDED} if the highest
     * unit count of any of the repeat sequences is not known
     */
    public int maxAlleleLength() {
        return isSymbolic() ? repeatAllele.maxLength() : alt.length();
    }

    /**
     * The difference between the length of the allele and the length of the reference repeat tract. This will be
     * positive for an expansion and negative for a contraction. Where the unit count of any of the
     * repeat sequences is imprecise this is the most likely change, with the range being given by the
     * {@link #minChangeLength()} and {@link #maxChangeLength()}.
     *
     * @return the difference in length between the allele and the reference repeat tract
     */
    @Override
    public int changeLength() {
        return alleleLength() - referenceLength();
    }

    /**
     * The smallest difference between the length of the allele and the length of the reference repeat tract, given
     * the {@link RepeatAllele#minLength()}. For example an allele known to have <em>at least</em> 50 CAG units, with a
     * reference repeat tract of 30 bases, has a minChangeLength of 120. This is the
     * same as the {@link #changeLength()} when the sequence is known or all the repeat sequences are precise.
     *
     * @return the difference in length between the shortest allele and the reference repeat tract
     */
    public int minChangeLength() {
        return minAlleleLength() - referenceLength();
    }

    /**
     * The largest difference between the length of the allele and the length of the reference repeat tract, given
     * the {@link RepeatAllele#maxLength()}. This is the same as the {@link #changeLength()} when the sequence is known
     * or all the repeat sequences are precise.
     *
     * @return the difference in length between the longest allele and the reference repeat tract, or
     * {@link CountConfidenceInterval#UNBOUNDED} if the highest unit count of any of the repeat sequences is not known
     */
    public int maxChangeLength() {
        int maxAlleleLength = maxAlleleLength();
        return maxAlleleLength == CountConfidenceInterval.UNBOUNDED ? CountConfidenceInterval.UNBOUNDED : maxAlleleLength - referenceLength();
    }

    /**
     * A {@link GenomicRepeatVariant} is precise when both the location of the reference repeat tract and the length of
     * the allele are known exactly. Unlike the other kinds of {@link GenomicVariant}, where this only describes the
     * {@link #coordinates()}, a repeat variant with precise coordinates will be imprecise if the unit count of any of
     * the repeat sequences of its {@link #repeatAllele()} is imprecise. Use {@link Coordinates#isPrecise()} or
     * {@link #hasPreciseAlleleLength()} to test these separately.
     *
     * @return true if the {@link #coordinates()} are precise and the allele {@link #hasPreciseAlleleLength()}
     */
    @Override
    public boolean isPrecise() {
        return coordinates.isPrecise() && hasPreciseAlleleLength();
    }

    /**
     * The length of the allele is known exactly when either the sequence of the allele is known, or the allele is
     * symbolic and its {@link #repeatAllele()} is precise. When this is true the {@link #changeLength()},
     * {@link #minChangeLength()} and {@link #maxChangeLength()} are all the same.
     *
     * @return true if the length of the allele is known exactly
     */
    public boolean hasPreciseAlleleLength() {
        // The length of a known alt sequence is exact, whatever the repeat sequences describing it say. A symbolic
        // allele is as precise as its repeat sequences.
        return !isSymbolic() || repeatAllele.isPrecise();
    }

    /**
     * @return the type of the symbolic allele, such as {@link VariantType#CNV_TR} or {@link VariantType#STR},
     * otherwise {@link VariantType#REPEAT} when the sequence is known. The {@link VariantType#baseType()} is always
     * {@link VariantType#REPEAT}.
     */
    @Override
    public VariantType variantType() {
        return isSymbolic() ? VariantType.parseType(alt) : VariantType.REPEAT;
    }

    @Override
    public boolean isBreakend() {
        return false;
    }

    /**
     * Returns this variant on the given strand. Changing the strand will reverse complement the {@link #ref()} and, if
     * the sequence is known, the {@link #alt()}. The {@link #repeatAllele()} is reverse complemented, so as to describe
     * the same allele on the other strand.
     */
    @Override
    public GenomicRepeatVariant withStrand(Strand other) {
        if (this.strand == other) {
            return this;
        }
        String refRevComp = NucleotideSeq.reverseComplement(ref);
        String altRevComp = isSymbolic() ? alt : NucleotideSeq.reverseComplement(alt);
        return new GenomicRepeatVariant(contig, id, other, coordinates.invert(contig), refRevComp, altRevComp, repeatAllele.reverseComplement());
    }

    @Override
    public GenomicRepeatVariant withCoordinateSystem(CoordinateSystem coordinateSystem) {
        if (this.coordinates.coordinateSystem() == coordinateSystem) {
            return this;
        }
        return new GenomicRepeatVariant(contig, id, strand, coordinates.withCoordinateSystem(coordinateSystem), ref, alt, repeatAllele);
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (!(o instanceof GenomicRepeatVariant that)) return false;
        return strand == that.strand && contig.equals(that.contig) && coordinates.equals(that.coordinates) && ref.equals(that.ref) && alt.equals(that.alt) && repeatAllele.equals(that.repeatAllele);
    }

    @Override
    public int hashCode() {
        return Objects.hash(contig, strand, coordinates, ref, alt, repeatAllele);
    }

    @Override
    public String toString() {
        return "GenomicRepeatVariant{" +
               "contig=" + contigId() +
               ", id='" + id + '\'' +
               ", strand=" + strand +
               ", " + CoordinatesFormat.formatCoordinates(coordinates) +
               ", ref='" + ref + '\'' +
               ", alt='" + alt + '\'' +
               ", repeatAllele=" + repeatAllele +
               ", length=" + length() +
               ", changeLength=" + changeLength() +
               '}';
    }
}
