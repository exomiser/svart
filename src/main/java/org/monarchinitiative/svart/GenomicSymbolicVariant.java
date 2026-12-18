package org.monarchinitiative.svart;

import org.monarchinitiative.svart.variant.DefaultSymbolicVariant;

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
