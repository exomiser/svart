package org.monarchinitiative.svart;

import org.monarchinitiative.svart.coordinates.CoordinatesFormat;

import java.util.Objects;

/**
 * @author Jules Jacobsen <j.jacobsen@qmul.ac.uk>
 * @author Daniel Danis <daniel.danis@jax.org>
 */
record ResolvedGenomicBreakend(Contig contig, String id, Strand strand, Coordinates coordinates) implements GenomicBreakend {

    ResolvedGenomicBreakend {
        GenomicRegion.requireValid(contig, strand, coordinates);
        Objects.requireNonNull(id);
        if (coordinates.length() != 0) {
            throw new IllegalArgumentException("Breakend " + contig.id() + " " + strand + " " + coordinateSystem() + " " + start() + "-" + end() + " cannot have a length > 0");
        }
    }

    static ResolvedGenomicBreakend of(Contig contig, String id, Strand strand, CoordinateSystem coordinateSystem, int start, int end) {
        Coordinates coordinates = Coordinates.of(coordinateSystem, start, end);
        return new ResolvedGenomicBreakend(contig, id, strand, coordinates);
    }

        /**
         * Create partial breakend from coordinates in the given {@link CoordinateSystem}.
         */
    static ResolvedGenomicBreakend of(Contig contig, String id, Strand strand, Coordinates coordinates) {
        return new ResolvedGenomicBreakend(contig, id, strand, coordinates);
    }

    @Override
    public String id() {
        return id;
    }

    @Override
    public GenomicBreakend withStrand(Strand strand) {
        return this.strand == strand ? this : new ResolvedGenomicBreakend(contig, id, strand, coordinates.invert(contig));
    }

    @Override
    public GenomicBreakend withCoordinateSystem(CoordinateSystem coordinateSystem) {
        return this.coordinateSystem() == coordinateSystem ?  this : new ResolvedGenomicBreakend(contig, id, strand, coordinates.withCoordinateSystem(coordinateSystem));
    }

    @Override
    public String toString() {
        return "GenomicBreakend{" +
               "contig=" + contigId() +
               ", id='" + id + '\'' +
               ", strand=" + strand() +
               ", " + CoordinatesFormat.formatCoordinates(coordinates()) +
               '}';
    }
}
