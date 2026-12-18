package org.monarchinitiative.svart;

import org.junit.jupiter.api.Test;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.*;

/**
 * @author Jules Jacobsen <j.jacobsen@qmul.ac.uk>
 */
class ResolvedGenomicBreakendTest {

    private static final Contig ctg1 = TestContig.of(1, 10);

    @Test
    void properties() {
        int position = 3;
        ConfidenceInterval ciPos = ConfidenceInterval.of(-2, 1);
        Coordinates coordinates = Coordinates.of(CoordinateSystem.zeroBased(), position, ciPos, position, ciPos);
        GenomicBreakend breakend = GenomicBreakend.of(ctg1, "a", Strand.POSITIVE, coordinates);

        assertThat(breakend.contig(), equalTo(ctg1));
        assertThat(breakend.strand(), equalTo(Strand.POSITIVE));
        assertThat(breakend.coordinates(), equalTo(coordinates));
        assertThat(breakend.id(), equalTo("a"));
    }

    @org.junit.jupiter.params.ParameterizedTest
    @org.junit.jupiter.params.provider.CsvSource({
            // ctg1 has length 10. Positions are the zero-based position of the break
            "POSITIVE, -1, true",
            "POSITIVE,  0, true",
            "POSITIVE,  1, false",
            "POSITIVE,  9, false",
            "POSITIVE, 10, true",
            "POSITIVE, 11, true",
            "NEGATIVE,  0, true",
            "NEGATIVE,  5, false",
            "NEGATIVE, 10, true",
    })
    void isTelomeric(Strand strand, int position, boolean expected) {
        GenomicBreakend breakend = GenomicBreakend.of(ctg1, "a", strand, Coordinates.of(CoordinateSystem.zeroBased(), position, position));
        assertThat(breakend.isTelomeric(), equalTo(expected));
        assertThat(breakend.toOppositeStrand().isTelomeric(), equalTo(expected));
        assertThat(breakend.withCoordinateSystem(CoordinateSystem.oneBased()).isTelomeric(), equalTo(expected));
    }

    @Test
    void withStrand() {
        int position = 3;
        ConfidenceInterval ciPos = ConfidenceInterval.of(-2, 1);
        Coordinates coordinates = Coordinates.of(CoordinateSystem.zeroBased(), position, ciPos, position, ciPos);
        GenomicBreakend posBreakend = GenomicBreakend.of(ctg1, "a", Strand.POSITIVE, coordinates);

        assertThat(posBreakend.withStrand(Strand.POSITIVE), is(sameInstance(posBreakend)));

        GenomicBreakend negBreakend = posBreakend.withStrand(Strand.NEGATIVE);
        assertThat(negBreakend.contig(), equalTo(ctg1));
        assertThat(negBreakend.strand(), equalTo(Strand.NEGATIVE));
        assertThat(negBreakend.coordinateSystem(), equalTo(CoordinateSystem.ZERO_BASED));
        assertThat(negBreakend.start(), equalTo(7));
        assertThat(negBreakend.end(), equalTo(7));
        assertThat(negBreakend.id(), is("a"));
    }

    @Test
    void unresolved() {
        GenomicBreakend unresolved = GenomicBreakend.unresolved(CoordinateSystem.ZERO_BASED);
        assertThat(unresolved.isUnresolved(), equalTo(true));
        assertThat(unresolved.contig(), equalTo(Contig.unknown()));
        assertThat(unresolved.strand(), equalTo(Strand.POSITIVE));
        assertThat(unresolved.coordinateSystem(), equalTo(CoordinateSystem.ZERO_BASED));
        assertThat(unresolved.start(), equalTo(0));
        assertThat(unresolved.end(), equalTo(0));
        assertThat(unresolved.id(), equalTo(""));
    }
}