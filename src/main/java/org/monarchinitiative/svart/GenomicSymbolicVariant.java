package org.monarchinitiative.svart;

import org.monarchinitiative.svart.variant.DefaultSymbolicVariant;

/**
 * A {@link GenomicVariant} with a symbolic alt allele, such as {@literal <DEL>}, {@literal <DUP>}, {@literal <INV>} or
 * {@literal <INS>}, whose length is described by its {@link #changeLength()}. Tandem repeat and copy number alleles
 * are represented by a {@link GenomicRepeatVariant} and a {@link GenomicCopyNumberVariant}, and the factory methods
 * throw an exception for these.
 * <p>
 * A {@literal <DEL>} or {@literal <DUP>} symbolic variant is a breakpoint, a deletion or tandem duplication of the
 * sequence, i.e. the VCF SVCLAIM of J or DJ. A {@literal <DEL>} or {@literal <DUP>} which is a change in the abundance
 * of the segment, an SVCLAIM of D, is a {@link GenomicCopyNumberVariant}. See {@link GenomicCopyNumberVariant} for
 * details.
 *
 * @since 2.0.0
 */
public sealed interface GenomicSymbolicVariant extends GenomicVariant permits DefaultSymbolicVariant {

    static GenomicSymbolicVariant of(Contig contig, Strand strand, CoordinateSystem coordinateSystem, int start, int end, String ref, String alt, int changeLength) {
        return of(contig, "", strand, Coordinates.of(coordinateSystem, start, end), ref, alt, changeLength);
    }

    static GenomicSymbolicVariant of(Contig contig, String id, Strand strand, CoordinateSystem coordinateSystem, int start, int end, String ref, String alt, int changeLength) {
        return of(contig, id, strand, Coordinates.of(coordinateSystem, start, end), ref, alt, changeLength);
    }

    static GenomicSymbolicVariant of(Contig contig, Strand strand, Coordinates coordinates, String ref, String alt, int changeLength) {
        return of(contig, "", strand, coordinates, ref, alt, changeLength);
    }

    static GenomicSymbolicVariant of(Contig contig, String id, Strand strand, Coordinates coordinates, String ref, String alt, int changeLength) {
        return DefaultSymbolicVariant.of(contig, id, strand, coordinates, ref, alt, changeLength);
    }
}
