package org.monarchinitiative.svart.region;

import org.monarchinitiative.svart.GenomicInterval;
import org.monarchinitiative.svart.Strand;
import org.monarchinitiative.svart.Contig;
import org.monarchinitiative.svart.Coordinates;
import org.monarchinitiative.svart.coordinates.CoordinatesFormat;

/**
 * Package-private default implementation of a {@link GenomicInterval}.
 *
 * @param contig
 * @param strand
 * @param coordinates
 */
public record DefaultGenomicInterval(Contig contig, Strand strand, Coordinates coordinates) implements GenomicInterval, Comparable<GenomicInterval> {

    public DefaultGenomicInterval {
        GenomicInterval.requireValid(contig, strand, coordinates);
    }

    public static DefaultGenomicInterval of(Contig contig, Strand strand, Coordinates coordinates) {
        return new DefaultGenomicInterval(contig, strand, coordinates);
    }

    @Override
    public int compareTo(GenomicInterval o) {
        return GenomicInterval.compare(this, o);
    }

    @Override
    public String toString() {
        return "GenomicInterval{" +
               "contig=" + contigId() +
               ", strand=" + strand() +
               ", " + CoordinatesFormat.formatCoordinates(coordinates) +
               '}';
    }

}
