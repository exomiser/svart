package org.monarchinitiative.svart;

import org.junit.jupiter.api.Test;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.*;

class GenomicVariantWrapperTest {

    private static final TestContig contig = TestContig.of(1, 1000000);

    private static final GenomicVariant COMPACT_VARIANT = GenomicVariant.of(contig, Strand.POSITIVE, CoordinateSystem.ONE_BASED, 12345, "A", "G");
    

    record WrappedVariant(GenomicVariant genomicVariant) implements GenomicVariantWrapper<WrappedVariant> {

        @Override
        public WrappedVariant withGenomicVariant(GenomicVariant genomicVariant) {
            return new WrappedVariant(genomicVariant);
        }

    }

    @Test
    void genomicVariant() {
        WrappedVariant instance = new WrappedVariant(COMPACT_VARIANT);
        assertThat(instance.genomicVariant(), equalTo(COMPACT_VARIANT));
    }

    @Test
    void contig() {
        WrappedVariant instance = new WrappedVariant(COMPACT_VARIANT);
        assertThat(instance.contig(), equalTo(contig));
    }

    @Test
    void contigId() {
        WrappedVariant instance = new WrappedVariant(COMPACT_VARIANT);
        assertThat(instance.contigId(), equalTo(contig.id()));
    }

    @Test
    void contigName() {
        WrappedVariant instance = new WrappedVariant(COMPACT_VARIANT);
        assertThat(instance.contigName(), equalTo(contig.name()));
    }

    @Test
    void coordinates() {
        WrappedVariant instance = new WrappedVariant(COMPACT_VARIANT);
        assertThat(instance.coordinates(), equalTo(COMPACT_VARIANT.coordinates()));
    }

    @Test
    void start() {
        WrappedVariant instance = new WrappedVariant(COMPACT_VARIANT);
        assertThat(instance.start(), equalTo(12345));
        assertThat(instance.startZeroBased(), equalTo(12344));
        assertThat(instance.startStd(), equalTo(12344));
        assertThat(instance.startOnStrandWithCoordinateSystem(Strand.NEGATIVE, CoordinateSystem.ZERO_BASED), equalTo(987655));
    }

    @Test
    void end() {
        WrappedVariant instance = new WrappedVariant(COMPACT_VARIANT);
        assertThat(instance.end(), equalTo(12345));
        assertThat(instance.endZeroBased(), equalTo(12345));
        assertThat(instance.endStd(), equalTo(12345));
        assertThat(instance.endOnStrandWithCoordinateSystem(Strand.NEGATIVE, CoordinateSystem.ZERO_BASED), equalTo(987656));
    }

    @Test
    void startConfidenceInterval() {
        WrappedVariant instance = new WrappedVariant(COMPACT_VARIANT);
        assertThat(instance.startConfidenceInterval(), equalTo(ConfidenceInterval.precise()));
    }

    @Test
    void coordinateSystem() {
        WrappedVariant instance = new WrappedVariant(COMPACT_VARIANT);
        WrappedVariant instanceZeroBased = new WrappedVariant(COMPACT_VARIANT.toZeroBased());
        assertThat(instance.withCoordinateSystem(CoordinateSystem.ONE_BASED), equalTo(instance));
        assertThat(instance.withCoordinateSystem(CoordinateSystem.ZERO_BASED), equalTo(instanceZeroBased));
    }

    @Test
    void strand() {
        WrappedVariant instance = new WrappedVariant(COMPACT_VARIANT);
        WrappedVariant instanceNegative = new WrappedVariant(COMPACT_VARIANT.toNegativeStrand());
        assertThat(instance.withStrand(Strand.POSITIVE), equalTo(instance));
        assertThat(instance.toOppositeStrand(), equalTo(instanceNegative));
        assertThat(instance.withStrand(Strand.NEGATIVE), equalTo(instanceNegative));
    }
}