package org.monarchinitiative.svart.variant;

import org.monarchinitiative.svart.*;
import org.monarchinitiative.svart.sequence.NucleotideSeq;

import java.util.Objects;

/**
 * Default implementation of a sequence variant. Sequence variants are defined as precise nucleotide sequence changes as
 * opposed to symbolic ({@link DefaultSymbolicVariant}) or breakend ({@link GenomicBreakendVariant}) variants.
 * This class will not permit symbolic or breakend alleles to be used. But otherwise has no restriction on the allele
 * length or sequence, so long as it is contained within the contig and is a valid nucleotide character [A,C,G,T,N].
 * <p>
 * The static factory constructors of the {@link GenomicVariant} or {@link GenomicBreakendVariant} will automatically
 * create the correct implementation for the given alleles, so unless this specific implementation is desired it is likely
 * that the {@link GenomicVariant} static factory method will be more convenient.
 *
 * @param contig
 * @param id
 * @param strand
 * @param coordinates
 * @param ref
 * @param alt
 * @param variantType
 */
public record DefaultSequenceVariant(Contig contig, String id, Strand strand, Coordinates coordinates, String ref, String alt, VariantType variantType) implements GenomicSequenceVariant {

    public DefaultSequenceVariant {
        GenomicRegion.requireValid(contig, strand, coordinates);
        Objects.requireNonNull(ref);
        Objects.requireNonNull(alt);
        Objects.requireNonNull(variantType);
        VariantType.requireNonSymbolic(alt);
        VariantType.validateType(ref, alt, variantType);
        if (ref.length() != coordinates.length()) {
            throw new IllegalArgumentException("Ref allele length of " + ref.length() + " inconsistent with " + coordinates + " (length " + coordinates.length() + ") ref=" + ref + ", alt=" + alt);
        }
        id = GenomicVariant.cacheId(id);
        ref = GenomicVariant.validateRefAllele(ref);
        alt = GenomicVariant.validateAltAllele(alt);
    }

    public static DefaultSequenceVariant of(Contig contig, Strand strand, CoordinateSystem coordinateSystem, int start, String ref, String alt) {
        return of(contig, "", strand, coordinateSystem, start, ref, alt);
    }

    public static DefaultSequenceVariant of(Contig contig, String id, Strand strand, CoordinateSystem coordinateSystem, int start, String ref, String alt) {
        return of(contig, id, strand, Coordinates.ofAllele(coordinateSystem, start, ref), ref, alt);
    }

    public static DefaultSequenceVariant of(Contig contig, Strand strand, Coordinates coordinates, String ref, String alt) {
        return new DefaultSequenceVariant(contig, "", strand, coordinates, ref, alt, VariantType.parseType(ref, alt));
    }

    public static DefaultSequenceVariant of(Contig contig, String id, Strand strand, Coordinates coordinates, String ref, String alt) {
        return new DefaultSequenceVariant(contig, id, strand, coordinates, ref, alt, VariantType.parseType(ref, alt));
    }

    /**
     * @return
     */
    @Override
    public int changeLength() {
        return alt.length() - ref.length();
    }

    /**
     * @param other
     * @return
     */
    @Override
    public DefaultSequenceVariant withStrand(Strand other) {
        if (strand() == other) {
            return this;
        }
        String refRevComp = NucleotideSeq.reverseComplement(ref);
        String altRevComp = NucleotideSeq.reverseComplement(alt);
        return new DefaultSequenceVariant(contig(), id, other, coordinates().invert(contig()), refRevComp, altRevComp, variantType);
    }

    /**
     * @param coordinateSystem
     * @return
     */
    @Override
    public DefaultSequenceVariant withCoordinateSystem(CoordinateSystem coordinateSystem) {
        if (this.coordinateSystem() == coordinateSystem) {
            return this;
        }
        return new DefaultSequenceVariant(contig(), id, strand(), coordinates().withCoordinateSystem(coordinateSystem), ref, alt, variantType);
    }

    @Override
    public boolean isSymbolic() {
        return false;
    }

    @Override
    public boolean isBreakend() {
        return false;
    }

    @Override
    public int compareTo(GenomicVariant o) {
        return GenomicVariant.compare(this, o);
    }

    @Override
    public int hashCode() {
        return Objects.hash(contig, strand, coordinates, ref, alt, variantType);
    }

    // CAUTION! hashcode and equals are overridden here to explicitly ignore the id as the id can be arbitrary, whereas a variant's identity is determined by its change to the reference sequence

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        DefaultSequenceVariant that = (DefaultSequenceVariant) o;
        return Objects.equals(contig, that.contig) && strand == that.strand && Objects.equals(coordinates, that.coordinates) && Objects.equals(ref, that.ref) && Objects.equals(alt, that.alt) && variantType == that.variantType;
    }

    @Override
    public String toString() {
        return "SequenceVariant{" +
               "contig=" + contigId() +
               ", id='" + id + '\'' +
               ", strand=" + strand() +
               ", coordinateSystem=" + coordinateSystem() +
               ", start=" + start() +
               ", end=" + end() +
               ", ref='" + ref + '\'' +
               ", alt='" + alt + '\'' +
               ", variantType=" + variantType() +
               ", length=" + length() +
               ", changeLength=" + changeLength() +
               '}';
    }
}
