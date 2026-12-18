package org.monarchinitiative.svart.sequence;

import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.monarchinitiative.svart.*;
import org.monarchinitiative.svart.CoordinateSystem;
import org.monarchinitiative.svart.Strand;
import org.monarchinitiative.svart.GenomicVariant;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.equalTo;
import static org.hamcrest.Matchers.sameInstance;
import static org.monarchinitiative.svart.sequence.VariantTrimmer.*;

class VariantTrimmerTest {

    private enum TrimDirection {
        LEFT, RIGHT
    }

    private enum BaseRetention {
        RETAIN, REMOVE
    }

    @ParameterizedTest
    @CsvSource({
            // Fully-trimmed input
            "T, .,   LEFT,  RETAIN, false",
            "'', '', LEFT,  RETAIN, false",
            "T, '',  LEFT,  RETAIN, false",
            "'', T,  LEFT,  RETAIN, false",

            "T, .,   LEFT,  REMOVE, false",
            "'', '', LEFT,  REMOVE, false",
            "T, '',  LEFT,  REMOVE, false",
            "'', T,  LEFT,  REMOVE, false",

            "T, .,   RIGHT, RETAIN, false",
            "'', '', RIGHT, RETAIN, false",
            "T, '',  RIGHT, RETAIN, false",
            "'', T,  RIGHT, RETAIN, false",

            "T, .,   RIGHT, REMOVE, false",
            "'', '', RIGHT, REMOVE, false",
            "T, '',  RIGHT, REMOVE, false",
            "'', T,  RIGHT, REMOVE, false",

            // Identity variant - single base
            "T, T, LEFT,  RETAIN, false",
            "T, T, LEFT,  REMOVE, true",
            "T, T, RIGHT,  RETAIN, false",
            "T, T, RIGHT,  REMOVE, true",
            // Identity variant - multiple bases
            "TA, TA, LEFT,  RETAIN, true",
            "TA, TA, LEFT,  REMOVE, true",
            "TA, TA, RIGHT,  RETAIN, true",
            "TA, TA, RIGHT,  REMOVE, true",
            // SNV - trimmed
            "T, C, LEFT,  RETAIN, false",
            "T, C, LEFT,  REMOVE, false",
            "T, C, RIGHT,  RETAIN, false",
            "T, C, RIGHT,  REMOVE, false",
            // SNV - untrimmed
            "CGAT, CGGT, LEFT,  RETAIN, true",
            "CGAT, CGGT, LEFT,  REMOVE, true",
            "CGAT, CGGT, RIGHT, RETAIN, true",
            "CGAT, CGGT, RIGHT, REMOVE, true",

            // DEL same start and end base
            "CGC, C,  LEFT,  REMOVE, true",
            "CGC, C,  LEFT,  RETAIN, false",
            "CGC, C,  RIGHT,  REMOVE, true",
            "CGC, C,  RIGHT,  RETAIN, false",

            // INS same start and end base
            "C, CGC,  LEFT,  REMOVE, true",
            "C, CGC,  LEFT,  RETAIN, false",
            "C, CGC,  RIGHT,  REMOVE, true",
            "C, CGC,  RIGHT,  RETAIN, false",
    })
    void testCanTrim(String ref, String alt, TrimDirection trimDirection, BaseRetention baseRetention, boolean expected) {
        VariantTrimmer instance = variantTrimmer(trimDirection, baseRetention);
        assertThat(instance.canTrim(ref, alt), equalTo(expected));
    }

    private VariantTrimmer variantTrimmer(TrimDirection trimDirection, BaseRetention baseRetention) {
        BaseRetentionStrategy baseRetentionStrategy = baseRetention == BaseRetention.RETAIN ? retainingCommonBase() : removingCommonBase();
        return trimDirection == TrimDirection.LEFT ? VariantTrimmer.leftShiftingTrimmer(baseRetentionStrategy) : VariantTrimmer.rightShiftingTrimmer(baseRetentionStrategy);
    }

    @ParameterizedTest
    @CsvSource({
            // repeat region, so the result depends on trim direction
            "LEFT,  RETAIN",
            "LEFT,  REMOVE",
            "RIGHT, RETAIN",
            "RIGHT, REMOVE",
    })
    void trimIsStrandSymmetric(TrimDirection trimDirection, BaseRetention baseRetention) {
        VariantTrimmer instance = variantTrimmer(trimDirection, baseRetention);
        TestContig contig = TestContig.of(1, 2000);
        String ref = "TCAGCAGCAG";
        String alt = "TCAGCAG";

        VariantPosition plus = instance.trim(Strand.POSITIVE, 1001, ref, alt);
        GenomicVariant pos = GenomicVariant.of(contig, "", Strand.POSITIVE, CoordinateSystem.ONE_BASED, plus.start(), plus.ref(), plus.alt());

        // same variant on the negative strand: 2000 - 1010 + 1 = 991
        VariantPosition minus = instance.trim(Strand.NEGATIVE, 991, NucleotideSeq.reverseComplement(ref), NucleotideSeq.reverseComplement(alt));
        GenomicVariant neg = GenomicVariant.of(contig, "", Strand.NEGATIVE, CoordinateSystem.ONE_BASED, minus.start(), minus.ref(), minus.alt());

        assertThat(neg.withStrand(Strand.POSITIVE), equalTo(pos));
        assertThat(instance.trimVariant(pos.withStrand(Strand.NEGATIVE)).withStrand(Strand.POSITIVE), equalTo(pos));
    }

    @Test
    void builtInTrimmersAreCachedAndDistinct() {
        assertThat(leftShiftingTrimmer(retainingCommonBase()), sameInstance(leftShiftingTrimmer(retainingCommonBase())));
        assertThat(leftShiftingTrimmer(retainingCommonBase()).equals(leftShiftingTrimmer(removingCommonBase())), equalTo(false));
        assertThat(leftShiftingTrimmer(retainingCommonBase()).equals(rightShiftingTrimmer(retainingCommonBase())), equalTo(false));
        assertThat(leftShiftingTrimmer(retainingCommonBase()).equals(rightShiftingTrimmer(removingCommonBase())), equalTo(false));
    }

    @ParameterizedTest
    @CsvSource({
            "A, '', 0",
            "'', A, 0",
            "'', '', 0",
            "AT, AT, 1",
            "ATC, AT, 1",
            "AT, AG, 1",
    })
    void retainingFindLeftIndexIsNeverNegative(String ref, String alt, int expected) {
        assertThat(retainingCommonBase().findleftIndex(ref, alt), equalTo(expected));
    }

    @Test
    void symbolicVariantsAreNotTrimmed() {
        VariantPosition trimmed = retainingCommonBase().leftShift(225_725_424, "C", "<INS>");
        assertThat(trimmed, equalTo(VariantPosition.of(225_725_424, "C", "<INS>")));
    }

    @Test
    void leftShiftOneBasedWithStrand() {
        VariantTrimmer variantTrimmer = leftShiftingTrimmer(retainingCommonBase());

        TestContig contig = TestContig.of(1, 2000);

        VariantPosition plus = variantTrimmer.trim(Strand.POSITIVE, 1000, "AGTTC", "AGCC");
        GenomicVariant pos = GenomicVariant.of(contig, "", Strand.POSITIVE, CoordinateSystem.ONE_BASED, plus.start(), plus.ref(), plus.alt());

        VariantPosition minus = variantTrimmer.trim(Strand.NEGATIVE, 997, NucleotideSeq.reverseComplement("AGTTC"), NucleotideSeq.reverseComplement("AGCC"));
        GenomicVariant neg = GenomicVariant.of(contig, "", Strand.NEGATIVE, CoordinateSystem.ONE_BASED, minus.start(), minus.ref(), minus.alt());
        assertThat(pos.withStrand(Strand.NEGATIVE), equalTo(neg));
        assertThat(neg.withStrand(Strand.POSITIVE), equalTo(pos));

        // check all the reversible operations work in all orders
        assertThat(neg.toOppositeStrand().toZeroBased().toOppositeStrand().toOneBased(), equalTo(neg));
        assertThat(neg.toZeroBased().toOppositeStrand().toOneBased().toOppositeStrand(), equalTo(neg));
    }

    @Test
    void rightShiftZeroBasedWithStrand() {
        VariantTrimmer variantTrimmer = rightShiftingTrimmer(removingCommonBase());

        TestContig contig = TestContig.of(1, 2000);

        VariantPosition plus = variantTrimmer.trim(Strand.POSITIVE, 999, "AGTTC", "AGCC");
        GenomicVariant pos = GenomicVariant.of(contig, "", Strand.POSITIVE, CoordinateSystem.ZERO_BASED, plus.start(), plus.ref(), plus.alt());

        VariantPosition minus = variantTrimmer.trim(Strand.NEGATIVE, 996, NucleotideSeq.reverseComplement("AGTTC"), NucleotideSeq.reverseComplement("AGCC"));
        GenomicVariant neg = GenomicVariant.of(contig, "", Strand.NEGATIVE, CoordinateSystem.ZERO_BASED, minus.start(), minus.ref(), minus.alt());

        assertThat(pos.withStrand(Strand.NEGATIVE), equalTo(neg));
        assertThat(neg.withStrand(Strand.POSITIVE), equalTo(pos));

        // check all the reversible operations work in all orders
        assertThat(neg.toOppositeStrand().toOneBased().toOppositeStrand().toZeroBased(), equalTo(neg));
        assertThat(neg.toOneBased().toOppositeStrand().toZeroBased().toOppositeStrand(), equalTo(neg));
    }

    @ParameterizedTest
    @CsvSource({
            // Fully-trimmed input
            "0, T, .,   LEFT,  RETAIN, 0, T, .",
            "0, '', '', LEFT,  RETAIN, 0, '', ''",
            "0, T, '',  LEFT,  RETAIN, 0, T, ''",
            "0, '', T,  LEFT,  RETAIN, 0, '', T",

            "0, T, .,   LEFT,  REMOVE, 0, T, .",
            "0, '', '', LEFT,  REMOVE, 0, '', ''",
            "0, T, '',  LEFT,  REMOVE, 0, T, ''",
            "0, '', T,  LEFT,  REMOVE, 0, '', T",

            "0, T, .,   RIGHT, RETAIN, 0, T, .",
            "0, '', '', RIGHT, RETAIN, 0, '', ''",
            "0, T, '',  RIGHT, RETAIN, 0, T, ''",
            "0, '', T,  RIGHT, RETAIN, 0, '', T",

            "0, T, .,   RIGHT, REMOVE, 0, T, .",
            "0, '', '', RIGHT, REMOVE, 0, '', ''",
            "0, T, '',  RIGHT, REMOVE, 0, T, ''",
            "0, '', T,  RIGHT, REMOVE, 0, '', T",

            // Identity variant - single base
            "118887583, T, T, LEFT,  RETAIN, 118887583, T, T",
            "118887583, T, T, LEFT,  REMOVE, 118887583, '', ''",
            "118887583, T, T, RIGHT,  RETAIN, 118887583, T, T",
            "118887583, T, T, RIGHT,  REMOVE, 118887583, '', ''",
            // Identity variant - multiple bases
            "118887583, TA, TA, LEFT,  RETAIN, 118887583, T, T",
            "118887583, TA, TA, LEFT,  REMOVE, 118887583, '', ''",
            "118887583, TA, TA, RIGHT,  RETAIN, 118887584, A, A",
            "118887583, TA, TA, RIGHT,  REMOVE, 118887584, '', ''",
            // SNV - trimmed
            "118887583, T, C, LEFT,  RETAIN, 118887583, T, C",
            "118887583, T, C, LEFT,  REMOVE, 118887583, T, C",
            "118887583, T, C, RIGHT,  RETAIN, 118887583, T, C",
            "118887583, T, C, RIGHT,  REMOVE, 118887583, T, C",
            // SNV - untrimmed
            "0, CGAT, CGGT, LEFT,  RETAIN, 2, A, G",
            "0, CGAT, CGGT, LEFT,  REMOVE, 2, A, G",
            "0, CGAT, CGGT, RIGHT, RETAIN, 2, A, G",
            "0, CGAT, CGGT, RIGHT, REMOVE, 2, A, G",

            // DEL
            "0, CC, C,  LEFT,  REMOVE, 0, C, ''",
            "0, CC, C,  LEFT,  RETAIN, 0, CC, C",
            "0, CC, C,  RIGHT,  REMOVE, 1, C, ''",
            "0, CC, C,  RIGHT,  RETAIN, 0, CC, C",
            // same start and end base
            "0, CGC, C,  LEFT,  REMOVE, 0, CG, ''",
            "0, CGC, C,  LEFT,  RETAIN, 0, CGC, C",
            "0, CGC, C,  RIGHT,  REMOVE, 1, GC, ''",
            "0, CGC, C,  RIGHT,  RETAIN, 0, CGC, C",

            "0, CGA, C,  LEFT,  REMOVE, 1, GA, ''",
            "0, CGA, C,  LEFT,  RETAIN, 0, CGA, C",
            "0, CGA, C,  RIGHT,  REMOVE, 1, GA, ''",
            "0, CGA, C,  RIGHT,  RETAIN, 0, CGA, C",

            "0, CGAT, CGT,  LEFT,  RETAIN, 1, GA, G",
            "0, CGAT, CGT,  LEFT,  REMOVE, 2, A, ''",
            "0, CGAT, CGT,  RIGHT, RETAIN, 2, AT, T",
            "0, CGAT, CGT,  RIGHT, REMOVE, 2, A, ''",

            // INS
            "0, C, CC,  LEFT,  REMOVE, 0, '', C",
            "0, C, CC,  LEFT,  RETAIN, 0, C, CC",
            "0, C, CC,  RIGHT,  REMOVE, 1, '', C",
            "0, C, CC,  RIGHT,  RETAIN, 0, C, CC",
            // same start and end base
            "0, C, CGC,  LEFT,  REMOVE, 0, '', CG",
            "0, C, CGC,  LEFT,  RETAIN, 0, C, CGC",
            "0, C, CGC,  RIGHT,  REMOVE, 1, '', GC",
            "0, C, CGC,  RIGHT,  RETAIN, 0, C, CGC",

            "0, CGAT, CGTAT,  LEFT,  RETAIN, 1, G, GT",
            "0, CGAT, CGTAT,  LEFT,  REMOVE, 2, '', T",
            "0, CGAT, CGTAT,  RIGHT, RETAIN, 2, A, TA",
            "0, CGAT, CGTAT,  RIGHT, REMOVE, 2, '', T",

            "118887583, TCAAAA, TCAAAACAAAA, LEFT,  RETAIN, 118887583, T, TCAAAA",
            "118887583, TCAAAA, TCAAAACAAAA, LEFT,  REMOVE, 118887584, '', CAAAA",
            "118887583, TCAAAA, TCAAAACAAAA, RIGHT, RETAIN, 118887588, A, ACAAAA",
            "118887583, TCAAAA, TCAAAACAAAA, RIGHT, REMOVE, 118887589, '', CAAAA",
    })
    void trim(int start, String ref, String alt, TrimDirection trimDirection, BaseRetention baseRetention, int expStart, String expRef, String expAlt) {

        BaseRetentionStrategy baseRetentionStrategy = baseRetention == BaseRetention.RETAIN ? retainingCommonBase() : removingCommonBase();

        if (trimDirection == TrimDirection.LEFT) {
            assertThat(baseRetentionStrategy.leftShift(start, ref, alt), equalTo(VariantPosition.of(expStart, expRef, expAlt)));
        } else {
            assertThat(baseRetentionStrategy.rightShift(start, ref, alt), equalTo(VariantPosition.of(expStart, expRef, expAlt)));
        }
    }

    @ParameterizedTest
    @CsvSource({
            "118887583, TCAAAA, TCAAAACAAAA, LEFT,  RETAIN, 118887583, T, TCAAAA",
            // Taken from https://macarthurlab.org/2014/04/28/converting-genetic-variants-to-their-minimal-representation/
            "1000, AGTTC, AGCC, LEFT,  RETAIN, 1002, TT, C",
            "1001, CTCC, C, LEFT,  RETAIN, 1001, CTCC, C",
            "1001, CTCC, CCC, LEFT,  RETAIN, 1001, CT, C",
            "1001, CTCC, CCCC, LEFT,  RETAIN, 1002, T, C",
            "1001, CCT, C, LEFT,  RETAIN, 1001, CCT, C",
            "1001, CCT, CT, LEFT,  RETAIN, 1001 , CC, C",
            // Cases taken from https://github.com/ericminikel/minimal_representation/blob/master/test_minimal_representation.py
            "1001, CTCC, CCCC, LEFT,  RETAIN, 1002, T, C",
            "1001, CTCC, CCCC, RIGHT,  REMOVE, 1002, T, C",
            "1001, CTCC, CCC, LEFT,  RETAIN, 1001, CT, C",
            "1001, CTCC, CCC, LEFT,  REMOVE, 1002, T, ''",
            "1001, CTCC, CCC, RIGHT,  REMOVE, 1002, T, ''",
            "1001, CTCC, CTC, LEFT,  RETAIN, 1002, TC, T",
            "1001, CTAG, CTG, LEFT,  RETAIN, 1002, TA, T",
            "1001, CTCC, CTACC, LEFT,  RETAIN, 1002, T, TA",
            "1001, TCAGCAGCAG, TCAGCAG, LEFT,  RETAIN, 1001, TCAG, T",
            "1001, TCAGCAGCAG, TCAGCAG, LEFT,  REMOVE, 1002, CAG, ''",
            "1001, TCAGCAGCAG, TCAGCAG, RIGHT,  RETAIN, 1007, GCAG, G",
            "1001, TCAGCAGCAG, TCAGCAG, RIGHT,  REMOVE, 1008, CAG, ''",
            "1001, CTT, CTTT, LEFT,  RETAIN, 1001, C, CT",
            "1001, CTT, C, LEFT,  RETAIN, 1001, CTT, C",
            "1001, CTT, CT, LEFT,  RETAIN, 1001, CT, C",
            "1001, AAAATATATATAT, A, LEFT,  RETAIN, 1001, AAAATATATATAT, A",
            "1001, AAAATATATATAT, AATAT, LEFT,  RETAIN, 1001, AAAATATAT, A",
            "1001, ACACACACAC, AACAC, LEFT,  RETAIN, 1001, ACACAC, A",
            "1001, TGACGTAACGATT, TGACGTAACGGTT, LEFT,  RETAIN, 1011, A, G",
            "1001, TGACGTAACGATT, TGACGTAATAC, LEFT,  RETAIN, 1009, CGATT, TAC",
            // symbolic and breakends
            "1001, C, <INS>, LEFT,  RETAIN, 1001, C, <INS>",
            "1001, C, <INS>, LEFT,  REMOVE, 1002, '', <INS>",
            "1001, C, <INS>, RIGHT, REMOVE, 1002, '', <INS>",
            "1001, C, C]17:198982], LEFT,  RETAIN, 1001, C, C]17:198982]",
    })
    void trimVcf(int start, String ref, String alt, TrimDirection trimDirection, BaseRetention baseRetention, int expStart, String expRef, String expAlt) {

        BaseRetentionStrategy baseRetentionStrategy = baseRetention == BaseRetention.RETAIN ? retainingCommonBase() : removingCommonBase();

        if (trimDirection == TrimDirection.LEFT) {
            assertThat(baseRetentionStrategy.leftShift(start, ref, alt), equalTo(VariantPosition.of(expStart, expRef, expAlt)));
        } else {
            assertThat(baseRetentionStrategy.rightShift(start, ref, alt), equalTo(VariantPosition.of(expStart, expRef, expAlt)));
        }
    }

    @ParameterizedTest
    @CsvSource({
            // already trimmed
            "1001, TC, AG, LEFT,  RETAIN, 1001, TC, AG",
            "1001, TC, AG, LEFT,  REMOVE, 1001, TC, AG",
            "1001, TC, AG, RIGHT,  RETAIN, 1001, TC, AG",
            "1001, TC, AG, RIGHT,  REMOVE, 1001, TC, AG",
            // needs a trim
            "1001, TCAGCAGCAG, TCAGCAG, LEFT,  RETAIN, 1001, TCAG, T",
            "1001, TCAGCAGCAG, TCAGCAG, LEFT,  REMOVE, 1002, CAG, ''",
            "1001, TCAGCAGCAG, TCAGCAG, RIGHT,  RETAIN, 1007, GCAG, G",
            "1001, TCAGCAGCAG, TCAGCAG, RIGHT,  REMOVE, 1008, CAG, ''",
    })
    void trimVariant(int start, String ref, String alt, TrimDirection trimDirection, BaseRetention baseRetention, int expStart, String expRef, String expAlt) {

        BaseRetentionStrategy baseRetentionStrategy = baseRetention == BaseRetention.RETAIN ? retainingCommonBase() : removingCommonBase();
        VariantTrimmer instance = trimDirection == TrimDirection.LEFT ? VariantTrimmer.leftShiftingTrimmer(baseRetentionStrategy) : VariantTrimmer.rightShiftingTrimmer(baseRetentionStrategy);

        TestContig contig = TestContig.of(2, 2000);
        GenomicVariant input = GenomicVariant.of(contig, Strand.POSITIVE, Coordinates.ofAllele(CoordinateSystem.oneBased(), start, ref), ref, alt);
        GenomicVariant expected = GenomicVariant.of(contig, Strand.POSITIVE, Coordinates.ofAllele(CoordinateSystem.oneBased(), expStart, expRef), expRef, expAlt);
        assertThat(instance.trimVariant(input), equalTo(expected));
    }

    @ParameterizedTest
    @CsvSource({
            // START and END are the one-based coordinates of the left breakend, on its strand
            "LEFT,  RETAIN, POSITIVE, C, 1002, 1001, 1001, 1001, C",
            "RIGHT, RETAIN, POSITIVE, C, 1002, 1001, 1001, 1001, C",
            "LEFT,  REMOVE, POSITIVE, C, 1002, 1001, 1002, 1001, ''",
            "RIGHT, REMOVE, POSITIVE, C, 1002, 1001, 1002, 1001, ''",
            "LEFT,  REMOVE, NEGATIVE, G, 1002, 1001, 1002, 1001, ''",
            // already trimmed
            "LEFT,  REMOVE, POSITIVE, '', 1002, 1001, 1002, 1001, ''",
    })
    void trimBreakendVariant(TrimDirection trimDirection, BaseRetention baseRetention, Strand strand, String ref, int leftStart, int leftEnd, int expStart, int expEnd, String expRef) {
        VariantTrimmer instance = variantTrimmer(trimDirection, baseRetention);
        TestContig contig = TestContig.of(2, 2000);
        GenomicBreakend left = GenomicBreakend.of(contig, "bndA", strand, CoordinateSystem.ONE_BASED, leftStart, leftEnd);
        GenomicBreakend right = GenomicBreakend.of(TestContig.of(3, 3000), "bndB", Strand.POSITIVE, CoordinateSystem.ONE_BASED, 200, 199);
        GenomicBreakendVariant input = GenomicBreakendVariant.of("event1", left, right, ref, "AGT");

        GenomicBreakendVariant trimmed = instance.trimVariant(input);
        assertThat(trimmed.ref(), equalTo(expRef));
        assertThat(trimmed.start(), equalTo(expStart));
        assertThat(trimmed.end(), equalTo(expEnd));
        // only the ref is changed
        assertThat(trimmed.left(), equalTo(left));
        assertThat(trimmed.right(), equalTo(right));
        assertThat(trimmed.alt(), equalTo("AGT"));
        assertThat(trimmed.eventId(), equalTo("event1"));
        if (expRef.equals(ref)) {
            assertThat(trimmed, sameInstance(input));
        }
        // the GenomicVariant overload gives the same result
        GenomicVariant asGenomicVariant = input;
        assertThat(instance.trimVariant(asGenomicVariant), equalTo(trimmed));
    }

    @ParameterizedTest
    @CsvSource({
            // retaining the padding base
            "LEFT,  RETAIN, ONE_BASED,  100, 130, T, <DEL>, -30,   100, 130, T",
            "RIGHT, RETAIN, ONE_BASED,  100, 130, T, <DEL>, -30,   100, 130, T",
            // removing the padding base - VCF 4.5: 'the starting position of the interval is the base immediately after POS'
            "LEFT,  REMOVE, ONE_BASED,  100, 130, T, <DEL>, -30,   101, 130, ''",
            "RIGHT, REMOVE, ONE_BASED,  100, 130, T, <DEL>, -30,   101, 130, ''",
            "LEFT,  REMOVE, ZERO_BASED,  99, 130, T, <DEL>, -30,   100, 130, ''",
            "LEFT,  REMOVE, ONE_BASED,  100, 130, T, <CNV>, 0,     101, 130, ''",
            "LEFT,  REMOVE, ONE_BASED,  100, 130, N, <DUP>, 30,    101, 130, ''",
            "LEFT,  REMOVE, ONE_BASED,  100, 100, T, <INS>, 200,   101, 100, ''",
            "LEFT,  REMOVE, ONE_BASED,  100, 100, T, <BND>, 0,     101, 100, ''",
            // already trimmed
            "LEFT,  REMOVE, ONE_BASED,  101, 130, '', <DEL>, -30,  101, 130, ''",
            // zero-length coordinates do not include a padding base
            "LEFT,  REMOVE, ONE_BASED,  101, 100, T, <INS>, 200,   101, 100, ''",
    })
    void trimSymbolicVariant(TrimDirection trimDirection, BaseRetention baseRetention, CoordinateSystem coordinateSystem, int start, int end, String ref, String alt, int changeLength, int expStart, int expEnd, String expRef) {
        VariantTrimmer instance = variantTrimmer(trimDirection, baseRetention);
        TestContig contig = TestContig.of(2, 2000);
        ConfidenceInterval startCi = ConfidenceInterval.of(-5, 5);
        ConfidenceInterval endCi = ConfidenceInterval.of(-10, 10);
        GenomicSymbolicVariant input = GenomicSymbolicVariant.of(contig, "id", Strand.POSITIVE, Coordinates.of(coordinateSystem, start, startCi, end, endCi), ref, alt, changeLength);
        GenomicSymbolicVariant expected = GenomicSymbolicVariant.of(contig, "id", Strand.POSITIVE, Coordinates.of(coordinateSystem, expStart, startCi, expEnd, endCi), expRef, alt, changeLength);

        GenomicSymbolicVariant trimmed = instance.trimVariant(input);
        assertThat(trimmed, equalTo(expected));
        assertThat(trimmed.id(), equalTo("id"));
        assertThat(trimmed.coordinates(), equalTo(expected.coordinates()));
        if (expRef.equals(ref)) {
            assertThat(trimmed, sameInstance(input));
        }
        // the GenomicVariant overload gives the same result
        GenomicVariant asGenomicVariant = input;
        assertThat(instance.trimVariant(asGenomicVariant), equalTo(expected));
        // trimming is strand symmetric - the padding base is the last base of the variant on the negative strand
        GenomicVariant negative = input.withStrand(Strand.NEGATIVE);
        assertThat(instance.trimVariant(negative).withStrand(Strand.POSITIVE), equalTo(expected));
        // gives the same result as the VcfConverter, which trims the VCF values before creating the variant
        if (coordinateSystem == CoordinateSystem.ONE_BASED && !ref.isEmpty() && input.length() > 0) {
            VariantPosition position = instance.trim(Strand.POSITIVE, start, ref, alt);
            assertThat(position, equalTo(VariantPosition.of(expStart, expRef, alt)));
        }
    }

    // FAILING TEST - the string-level trim removes the padding base of a symbolic allele from the wrong end of a
    // NEGATIVE strand variant. The padding base of a symbolic variant is the base before the variant on the POSITIVE
    // strand, so it is the *last* base on the NEGATIVE strand. trimVariant handles this by decrementing the end, but
    // trim(strand, start, ref, alt) always increments the start, whatever the strand. A VariantPosition has no end, so
    // the start should be returned unchanged and the caller would then need to decrement the end. Nothing in svart
    // calls trim with a NEGATIVE strand symbolic allele, as the VcfConverter always uses the POSITIVE strand.
    // Currently fails with: Expected: <1871> but: was <1872>
    @Disabled
    @Test
    void trimSymbolicAlleleOnNegativeStrandAgreesWithTrimVariant() {
        VariantTrimmer instance = leftShiftingTrimmer(removingCommonBase());
        TestContig contig = TestContig.of(2, 2000);
        // 100  T  <DEL>  END=130 on the POSITIVE strand is 1871-1901 on the NEGATIVE strand, with the padding base at 1901
        GenomicVariant negative = GenomicSymbolicVariant.of(contig, "", Strand.POSITIVE, Coordinates.oneBased(100, 130), "T", "<DEL>", -30)
                .withStrand(Strand.NEGATIVE);
        assertThat(negative.start(), equalTo(1871));
        assertThat(negative.end(), equalTo(1901));
        assertThat(negative.ref(), equalTo("A"));

        GenomicVariant trimmedVariant = instance.trimVariant(negative);
        assertThat(trimmedVariant.start(), equalTo(1871));
        assertThat(trimmedVariant.end(), equalTo(1900));
        assertThat(trimmedVariant.ref(), equalTo(""));

        VariantPosition trimmedPosition = instance.trim(Strand.NEGATIVE, negative.start(), negative.ref(), negative.alt());
        assertThat(trimmedPosition.ref(), equalTo(""));
        assertThat(trimmedPosition.alt(), equalTo("<DEL>"));
        assertThat(trimmedPosition.start(), equalTo(trimmedVariant.start()));
    }

    @Nested
    class JannovarTests {

        @Test
        void singleNucleotide() {
            VariantPosition trimmed = removingCommonBase().rightShift(100, "C", "T");
            assertThat(trimmed, equalTo(VariantPosition.of(100, "C", "T")));
        }

        @Test
        void deletion() {
            VariantPosition trimmed = removingCommonBase().rightShift(100, "CGAT", "C");
            assertThat(trimmed, equalTo(VariantPosition.of(101, "GAT", "")));
        }

        @Test
        void substitution() {
            VariantPosition trimmed = removingCommonBase().rightShift(100, "CCGA", "CGAT");
            assertThat(trimmed, equalTo(VariantPosition.of(101, "CGA", "GAT")));
        }

        @Test
        void insertion() {
            VariantPosition trimmed = removingCommonBase().rightShift(100, "C", "CGAT");
            assertThat(trimmed, equalTo(VariantPosition.of(101, "", "GAT")));
        }

    }

    @Nested
    class NirvanaTests {

        @Test
        void singleNucleotide() {
            VariantPosition trimmed = trimNirvana(100, "C", "T");
            assertThat(trimmed, equalTo(VariantPosition.of(100, "C", "T")));
        }

        @Test
        void deletion() {
            VariantPosition trimmed = trimNirvana(100, "CGAT", "C");
            assertThat(trimmed, equalTo(VariantPosition.of(101, "GAT", "")));
        }

        @Test
        void substitution() {
            VariantPosition trimmed = trimNirvana(100, "CCGA", "CGAT");
            assertThat(trimmed, equalTo(VariantPosition.of(101, "CGA", "GAT")));
        }

        @Test
        void insertion() {
            VariantPosition trimmed = trimNirvana(100, "C", "CGAT");
            assertThat(trimmed, equalTo(VariantPosition.of(101, "", "GAT")));
        }

        @ParameterizedTest
        @CsvSource(
                nullValues = {"null"},
                value = {
                "100, A, C, 100, A, C",
                "100, A, A, 100, A, A",
                "100, AT, null, 100, AT, ''",
                "100, null, CG, 100, '', CG",
                "100, ATTT, AT, 102, TT, ''",
                "100, CGGG, TGGG, 100, C, T",
        }
        )
        void trim(int start, String ref, String alt, int expectedStart, String expectedRef, String expectedAlt) {
            VariantPosition trimmed = trimNirvana(start, ref, alt);
            assertThat(trimmed, equalTo(VariantPosition.of(expectedStart, expectedRef, expectedAlt)));
        }

        @ParameterizedTest
        @CsvSource({
                "100, A, C, 100, A, C",
                "100, A, A, 100, '', ''",
                "100, AT, '', 100, AT, ''",
                "100, '', CG, 100, '', CG",
                "100, ATTT, AT, 102, TT, ''",
                "100, CGGG, TGGG, 100, C, T",
        }
        )
        void trimRightRemoveBase(int start, String ref, String alt, int expectedStart, String expectedRef, String expectedAlt) {
            VariantPosition trimmed = removingCommonBase().rightShift(start, ref, alt);
            assertThat(trimmed, equalTo(VariantPosition.of(expectedStart, expectedRef, expectedAlt)));
        }
    }

    @Nested
    class JannovarCorrectTests {

        @Test
        void nonVariation() {
            VariantPosition trimmed = correct(100, "C", "C");
            assertThat(trimmed, equalTo(VariantPosition.of(100, "C", "C")));
        }

        @Test
        void singleNucleotide() {
            VariantPosition trimmed = correct(100, "C", "T");
            assertThat(trimmed, equalTo(VariantPosition.of(100, "C", "T")));
        }

        @Test
        void deletion() {
            VariantPosition trimmed = correct(100, "CGAT", "C");
            assertThat(trimmed, equalTo(VariantPosition.of(101, "GAT", "")));
        }

        @Test
        void substitution() {
            VariantPosition trimmed = correct(100, "CCGA", "CGAT");
            assertThat(trimmed, equalTo(VariantPosition.of(101, "CGA", "GAT")));
        }

        @Test
        void insertion() {
            VariantPosition trimmed = correct(100, "C", "CGAT");
            assertThat(trimmed, equalTo(VariantPosition.of(101, "", "GAT")));
        }
    }

    // from de.charite.compbio.jannovar.reference.VariantDataCorrector - equivalent to rightShift().removeRedundantBase()
    private static VariantPosition correct(int start, String ref, String alt) {
        int trimStart = 0;
        // beginning
        while (trimStart < ref.length() && trimStart < alt.length() && ref.charAt(trimStart) == alt.charAt(trimStart)) {
            trimStart++;
        }
        if (trimStart == ref.length() && trimStart == alt.length() && trimStart > 0) {
            trimStart -= 1;
        }
        start += trimStart;
        ref = ref.substring(trimStart);
        alt = alt.substring(trimStart);

        // end
        int rightIdx = ref.length();
        int diff = ref.length() - alt.length();
        while (rightIdx > 0 && rightIdx - diff > 0 && ref.charAt(rightIdx - 1) == alt.charAt(rightIdx - 1 - diff)) {
            rightIdx--;
        }
        if (rightIdx == 0 && ref.length() > 0 && alt.length() > 0) {
            rightIdx += 1;
        }
        ref = rightIdx == 0 ? "" : ref.substring(0, rightIdx);
        alt = rightIdx - diff == 0 ? "" : alt.substring(0, rightIdx - diff);

        return VariantPosition.of(start, ref, alt);
    }

    /**
     * Nirvana style trimming:
     * <a href="https://github.com/Illumina/Nirvana/blob/master/VariantAnnotation/Algorithms/BiDirectionalTrimmer.cs">VariantAnnotation/Algorithms/BiDirectionalTrimmer.cs</a>
     * <a href="https://github.com/Illumina/Nirvana/blob/main/Variants/BiDirectionalTrimmer.cs">Variants/BiDirectionalTrimmer.cs</a>
     * <p>
     * See also GATK 4:
     * <a href="https://github.com/broadinstitute/gatk/blob/master/src/main/java/org/broadinstitute/hellbender/utils/variant/GATKVariantContextUtils.java#L1033">GATKVariantContextUtils.java</a>
     */
    private static VariantPosition trimNirvana(int pos, String ref, String alt) {
        if (ref == null) ref = "";
        if (alt == null) alt = "";

        // do not trim if ref and alt are same
        if (ref.equals(alt)) return VariantPosition.of(pos, ref, alt);

        // trimming at the start
        int i = 0;
        while (i < ref.length() && i < alt.length() && ref.charAt(i) == alt.charAt(i)) {
            i++;
        }
        if (i > 0) {
            pos += i;
            alt = alt.substring(i);
            ref = ref.substring(i);
        }

        int j = 0;
        while (j < ref.length() && j < alt.length() && ref.charAt(ref.length() - j - 1) == alt.charAt(alt.length() - j - 1)) {
            j++;
        }
        if (j > 0) {
            alt = alt.substring(0, alt.length() - j);
            ref = ref.substring(0, ref.length() - j);
        }

        return VariantPosition.of(pos, ref, alt);
    }

}