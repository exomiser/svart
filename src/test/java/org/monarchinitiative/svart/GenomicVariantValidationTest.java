package org.monarchinitiative.svart;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.function.Executable;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.MethodSource;
import org.monarchinitiative.svart.sequence.RepeatAllele;
import org.monarchinitiative.svart.sequence.RepeatSequence;
import org.monarchinitiative.svart.variant.CompactSequenceVariant;
import org.monarchinitiative.svart.variant.DefaultSequenceVariant;
import org.monarchinitiative.svart.variant.DefaultSymbolicVariant;

import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.equalTo;
import static org.junit.jupiter.api.Assertions.assertThrows;

/**
 * {@link GenomicVariant} is sealed, so
 * {@link #onShortContig} is an exhaustive switch: permitting a new implementation will not compile until a case is
 * added for it. Each case calls the implementation's canonical constructor directly, so the check must be in the
 * constructor and not only in a factory.
 */
class GenomicVariantValidationTest {

    // every sample sits beyond the end of this contig
    private static final Contig SHORT = TestContig.of(1, 5);

    private static final List<GenomicVariant> SAMPLES =
            List.of(
                    GenomicVariant.of(TestContigs.chr1, Strand.POSITIVE, CoordinateSystem.ONE_BASED, 100, "A", "T"),
                    GenomicVariant.of(TestContigs.chr1, Strand.POSITIVE, CoordinateSystem.ONE_BASED, 100, "A", "N"),
                    GenomicVariant.of(TestContigs.chr1, Strand.POSITIVE, CoordinateSystem.ONE_BASED, 100, 102, "A", "<DEL>", -3),
                    GenomicBreakendVariant.of("event",
                            GenomicBreakend.of(TestContigs.chr1, "left", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 101, 100),
                            GenomicBreakend.of(TestContigs.chr2, "right", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 201, 200),
                            "A", ""),
                    GenomicRepeatVariant.of(TestContigs.chr1, Strand.POSITIVE, Coordinates.oneBased(101, 130), "", "<CNV:TR>", RepeatAllele.of(RepeatSequence.of("CAG", 30))),
                    GenomicCopyNumberVariant.of(TestContigs.chr1, Strand.POSITIVE, Coordinates.oneBased(101, 130), "", "<CNV>", AlleleCopyNumber.of(2))
            );

    /**
     * Rebuilds the variant, unchanged apart from being moved onto a contig too short to hold it.
     */
    private static Executable onShortContig(GenomicVariant variant) {
        return switch (variant) {
            case DefaultSequenceVariant v ->
                    () -> new DefaultSequenceVariant(SHORT, v.id(), v.strand(), v.coordinates(), v.ref(), v.alt(), v.variantType());
            case CompactSequenceVariant v ->
                    () -> CompactSequenceVariant.of(SHORT, v.id(), v.strand(), v.coordinateSystem(), v.start(), v.ref(), v.alt());
            case GenomicSymbolicVariant v ->
                    () -> new DefaultSymbolicVariant(SHORT, v.id(), v.strand(), v.coordinates(), v.ref(), v.alt(), v.variantType(), v.changeLength());
            // a breakend variant has no coordinates of its own: it is only as valid as its breakends
            case GenomicBreakendVariant v ->
                    () -> new GenomicBreakendVariant(v.eventId(), GenomicBreakend.of(SHORT, v.left().id(), v.left().strand(), v.left().coordinates()), v.right(), v.ref(), v.alt());
            case GenomicRepeatVariant v ->
                    () -> new GenomicRepeatVariant(SHORT, v.id(), v.strand(), v.coordinates(), v.ref(), v.alt(), v.repeatAllele());
            case GenomicCopyNumberVariant v ->
                    () -> new GenomicCopyNumberVariant(SHORT, v.id(), v.strand(), v.coordinates(), v.ref(), v.alt(), v.copyNumber());
        };
    }

    private static Stream<Class<?>> implementations(Class<?> type) {
        if (type.isSealed()) {
            return Stream.of(type.getPermittedSubclasses()).flatMap(GenomicVariantValidationTest::implementations);
        }
        return Stream.of(type);
    }

    // The switch guarantees a case for every implementation, but not a sample to drive it.
    @Test
    void samplesCoverEveryImplementation() {
        Set<Class<?>> sampled = SAMPLES.stream().map(Object::getClass).collect(Collectors.toSet());
        assertThat(sampled, equalTo(implementations(GenomicVariant.class).collect(Collectors.toSet())));
    }

    private static Stream<GenomicVariant> samples() {
        return SAMPLES.stream();
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("samples")
    void constructorRejectsCoordinatesOffContig(GenomicVariant variant) {
        assertThrows(CoordinatesOutOfBoundsException.class, onShortContig(variant));
    }
}
