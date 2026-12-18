package org.monarchinitiative.svart;


/**
 *
 * @param <T>
 */
public interface GenomicVariantWrapper<T extends GenomicVariantWrapper<T>> extends GenomicRegion {

    GenomicVariant genomicVariant();

    T withGenomicVariant(GenomicVariant genomicVariant);

    @SuppressWarnings("unchecked")
    private T rewrap(GenomicVariant v) { return v == genomicVariant() ? (T) this : withGenomicVariant(v); }

    @Override
    default Contig contig() {
        return genomicVariant().contig();
    }

    @Override
    default int contigId() {
        return genomicVariant().contigId();
    }

    @Override
    default String contigName() {
        return genomicVariant().contigName();
    }

    @Override
    default Strand strand() {
        return genomicVariant().strand();
    }

    @Override
    default Coordinates coordinates() {
        return genomicVariant().coordinates();
    }

    @Override
    default T toZeroBased() {
        return withCoordinateSystem(CoordinateSystem.ZERO_BASED);
    }

    @Override
    default T toOneBased() {
        return withCoordinateSystem(CoordinateSystem.ONE_BASED);
    }

    @Override
    default T withCoordinateSystem(CoordinateSystem coordinateSystem) {
        return rewrap(genomicVariant().withCoordinateSystem(coordinateSystem));
    }

    @Override
    default CoordinateSystem coordinateSystem() {
        return genomicVariant().coordinateSystem();
    }

    @Override
    default int start() {
        return genomicVariant().start();
    }

    @Override
    default int end() {
        return genomicVariant().end();
    }

    @Override
    default int length() {
        return genomicVariant().length();
    }

    @Override
    default boolean isPrecise() {
        return genomicVariant().isPrecise();
    }

    default String id() {
        return genomicVariant().id();
    }

    default int changeLength() {
        return genomicVariant().changeLength();
    }

    default String ref() {
        return genomicVariant().ref();
    }

    default String alt() {
        return genomicVariant().alt();
    }

    default VariantType variantType() {
        return genomicVariant().variantType();
    }

    default boolean isSymbolic() {
        return genomicVariant().isSymbolic();
    }

    default boolean isBreakend() {
        return genomicVariant().isBreakend();
    }

    @Override
    default T toOppositeStrand() {
        return withStrand(strand().opposite());
    }

    @Override
    default T withStrand(Strand strand) {
        return rewrap(genomicVariant().withStrand(strand));
    }


    @Override
    default T toPositiveStrand() {
        return withStrand(Strand.POSITIVE);
    }


    @Override
    default T toNegativeStrand() {
        return withStrand(Strand.NEGATIVE);
    }

}
