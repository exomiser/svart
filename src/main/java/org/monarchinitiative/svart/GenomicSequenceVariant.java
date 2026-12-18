package org.monarchinitiative.svart;

import org.monarchinitiative.svart.variant.CompactSequenceVariant;
import org.monarchinitiative.svart.variant.DefaultSequenceVariant;

public sealed interface GenomicSequenceVariant extends GenomicVariant permits DefaultSequenceVariant, CompactSequenceVariant {

    static GenomicSequenceVariant of(Contig contig, Strand strand, Coordinates coordinates, String ref, String alt) {
        return of(contig, "", strand, coordinates, ref, alt);
    }

    static GenomicSequenceVariant of(Contig contig, String id, Strand strand, Coordinates coordinates, String ref, String alt) {
        VariantType.requireNonSymbolic(alt);
        if (ref.length() != coordinates.length()) {
            throw new IllegalArgumentException("Ref allele length of " + ref.length() + " inconsistent with " + coordinates + " (length " + coordinates.length() + ") ref=" + ref + ", alt=" + alt);
        }
        if (CompactSequenceVariant.canBeCompactVariant(ref, alt)) {
            return CompactSequenceVariant.of(contig, id, strand, coordinates.coordinateSystem(), coordinates.start(), ref, alt);
        }
        return DefaultSequenceVariant.of(contig, id, strand, coordinates, ref, alt);
    }

    static GenomicSequenceVariant of(Contig contig, Strand strand, CoordinateSystem coordinateSystem, int start, String ref, String alt) {
        return of(contig, "", strand, coordinateSystem, start, ref, alt);
    }

    static GenomicSequenceVariant of(Contig contig, String id, Strand strand, CoordinateSystem coordinateSystem, int start, String ref, String alt) {
        VariantType.requireNonSymbolic(alt);
        if (CompactSequenceVariant.canBeCompactVariant(ref, alt)) {
            return CompactSequenceVariant.of(contig, id, strand, coordinateSystem, start, ref, alt);
        }
        return DefaultSequenceVariant.of(contig, id, strand, coordinateSystem, start, ref, alt);
    }
}
