package org.monarchinitiative.svart;

/**
 * A broken end of a {@link Contig} used as a component of a {@link GenomicBreakendVariant}.
 *
 * @author Jules Jacobsen <j.jacobsen@qmul.ac.uk>
 * @author Daniel Danis <daniel.danis@jax.org>
 */
public sealed interface GenomicBreakend extends GenomicRegion permits ResolvedGenomicBreakend, UnresolvedGenomicBreakend {

    /**
     * @return id corresponding to id of the record (e.g. VCF) this breakend was created from
     */
    String id();

    // override Stranded<T> methods from ChromosomalRegion in order to return the more specific Breakend type
    @Override
    GenomicBreakend withStrand(Strand strand);

    @Override
    GenomicBreakend withCoordinateSystem(CoordinateSystem coordinateSystem);

    /**
     * Convert the breakend to opposite strand.
     */
    @Override
    default GenomicBreakend toOppositeStrand() {
        return withStrand(strand().opposite());
    }

    /**
     * @return <code>true</code> if the breakend is unresolved
     */
    default boolean isUnresolved() {
        return false;
    }

    /**
     * A breakend is telomeric when the break lies at, or beyond, either end of the {@link Contig}, i.e. there is no
     * contig sequence on one side of the break. This describes where the break is located and not how it was written
     * in VCF, so a break before the first base of a contig is telomeric whether it was read from a VCF record using
     * the virtual telomeric position 0 (e.g. {@code 1  0  .  N  .[13:123457[}) or from the mate of another record
     * (e.g. {@code C[1:1[}). An unresolved breakend is never telomeric.
     *
     * @return <code>true</code> if the breakend is located at, or beyond, either end of the contig
     */
    default boolean isTelomeric() {
        int start = startZeroBased();
        return start <= 0 || start >= contig().length();
    }

    static GenomicBreakend of(Contig contig, String id, Strand strand, CoordinateSystem coordinateSystem, int start, int end) {
        Coordinates coordinates = Coordinates.of(coordinateSystem, start, end);
        return ResolvedGenomicBreakend.of(contig, id, strand, coordinates);
    }

    static GenomicBreakend of(Contig contig, String id, Strand strand, Coordinates coordinates) {
        return ResolvedGenomicBreakend.of(contig, id, strand, coordinates);
    }

    static GenomicBreakend unresolved(CoordinateSystem coordinateSystem) {
        return UnresolvedGenomicBreakend.of(coordinateSystem);
    }

    static GenomicBreakend unresolved(CoordinateSystem coordinateSystem, String id) {
        return UnresolvedGenomicBreakend.of(coordinateSystem, id);
    }

}
