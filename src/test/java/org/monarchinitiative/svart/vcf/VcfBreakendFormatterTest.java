package org.monarchinitiative.svart.vcf;

import org.hamcrest.MatcherAssert;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.monarchinitiative.svart.*;
import org.monarchinitiative.svart.Contig;
import org.monarchinitiative.svart.assembly.GenomicAssembly;
import org.monarchinitiative.svart.CoordinateSystem;
import org.monarchinitiative.svart.Strand;
import org.monarchinitiative.svart.sequence.NucleotideSeq;
import org.monarchinitiative.svart.GenomicBreakend;
import org.monarchinitiative.svart.GenomicBreakendVariant;
import org.monarchinitiative.svart.sequence.VariantTrimmer;

import java.nio.file.Path;
import java.util.Arrays;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.equalTo;

/**
 * @author Jules Jacobsen <j.jacobsen@qmul.ac.uk>
 */
class VcfBreakendFormatterTest {

    private final GenomicAssembly b37 = GenomicAssembly.readAssembly(Path.of("src/test/resources/GCF_000001405.25_GRCh37.p13_assembly_report.txt"));
    private final VcfConverter vcfConverter = new VcfConverter(b37, VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.retainingCommonBase()));

    @ParameterizedTest
    @CsvSource({
            // EXPECTED_ALT is the inserted sequence, on the strand of the left breakend, returned by GenomicBreakendVariant.alt()
            //#CHROM  POS ID   REF  ALT         MATEID EVENTID  EXPECTED_ALT
            "2,  321681, bndW, G, G]17:198982], bndY, event1, ''",
            "2,  321682, bndV, T, ]13:123456]T, bndU, event2, ''",
            "13, 123456, bndU, C, C[2:321682[,  bndV, event2, ''",
            "13, 123457, bndX, A, [17:198983[A, bndZ, event3, ''",
            "17, 198982, bndY, A, A]2:321681],  bndW, event1, ''",
            "17, 198983, bndZ, C, [13:123457[C, bndX, event3, ''",
            "17, 198983, bndZ, C, C., '', event4, ''",
            "17, 198983, bndZ, C, .C, '', event5, ''",
            // telomeric breakends at the virtual positions 0 and length + 1 (chr1 length = 249250621)
            "1,  0, bndX, N, .[13:123457[, bndV, event6, ''",
            "1,  0, bndX, N, ]13:123457]., bndV, event6, ''",
            "13, 123457, bndV, A, ]1:0]A, bndX, event6, ''",
            "1,  249250622, bndX, N, .[13:123457[, bndV, event7, ''",
            "1,  249250622, bndX, N, ]13:123457]., bndV, event7, ''",
            "13, 123457, bndV, A, A[1:249250622[, bndX, event7, ''",
            // telomeric breakends with inserted bases - the alt is on the strand of the left breakend
            "1,  0, bndX, N, .ACG[13:123457[, bndV, event8, ACG",
            "1,  0, bndX, N, ]13:123457]ACG., bndV, event8, CGT",
            "13, 123457, bndV, A, ]1:0]ACGA, bndX, event8, CGT",
            "1,  249250622, bndX, N, .ACG[13:123457[, bndV, event9, ACG",
            "1,  249250622, bndX, N, ]13:123457]ACG., bndV, event9, CGT",
    })
    void roundTrip(String chr, int pos, String id, String ref, String alt, String mateId, String eventId, String expectedAlt) {
        GenomicBreakendVariant breakendVariant = vcfConverter.convertBreakend(vcfConverter.parseContig(chr), id, pos, ConfidenceInterval.precise(), ref, alt, ConfidenceInterval.precise(), mateId, eventId);
        assertThat(breakendVariant.alt(), equalTo(expectedAlt));
        assertThat(breakendVariant.changeLength(), equalTo(expectedAlt.length()));
        assertThat(VcfBreakendFormatter.makePosVcfField(breakendVariant), equalTo(pos));
        assertThat(VcfBreakendFormatter.makeAltVcfField(breakendVariant), equalTo(alt));
    }

    @ParameterizedTest
    @CsvSource({
            // EXPECTED_ALT is the inserted sequence, on the strand of the left breakend, returned by GenomicBreakendVariant.alt()
            //#CHROM  POS ID   REF  ALT         MATEID EVENTID  EXPECTED_ALT
            "2,  321682, bndV, T, ]13:123456]AGTNNNNNCAT, bndU, event2, TGNNNNNACT",
            "13, 123456, bndU, C, CAGTNNNNNCA[2:321682[,  bndV, event2, AGTNNNNNCA",
            // single breakends with inserted sequence
            "17, 198983, bndZ, C, CAGT., '', event4, AGT",
            "17, 198983, bndZ, C, .AGTC, '', event5, ACT",
    })
    void roundTripWithInsertedSequence(String chr, int pos, String id, String ref, String alt, String mateId, String eventId, String expectedAlt) {
        GenomicBreakendVariant breakendVariant = vcfConverter.convertBreakend(vcfConverter.parseContig(chr), id, pos, ref, alt, mateId, eventId);
        assertThat(breakendVariant.alt(), equalTo(expectedAlt));
        assertThat(breakendVariant.changeLength(), equalTo(expectedAlt.length()));
        assertThat(VcfBreakendFormatter.makePosVcfField(breakendVariant), equalTo(pos));
        assertThat(VcfBreakendFormatter.makeAltVcfField(breakendVariant), equalTo(alt));
    }

    @ParameterizedTest
    @CsvSource({
            // START and END are the one-based start and end of the GenomicBreakendVariant on the strand of the left breakend
            // (chr2 length = 243199373, chr13 length = 115169878, chr17 length = 81195210)
            //#CHROM  POS ID   REF  ALT         MATEID  STRAND  START  END  EXPECTED_VCF_ALT
            "2,  321681, bndW, G, G]17:198982], bndY,   POSITIVE, 321682, 321681,       N]17:198982]",
            "2,  321682, bndV, T, ]13:123456]T, bndU,   NEGATIVE, 242877693, 242877692, ]13:123456]N",
            "13, 123456, bndU, C, C[2:321682[,  bndV,   POSITIVE, 123457, 123456,       N[2:321682[",
            "13, 123457, bndX, A, [17:198983[A, bndZ,   NEGATIVE, 115046423, 115046422, [17:198983[N",
            "13, 123456, bndU, C, CAGTNNNNNCA[2:321682[,  bndV, POSITIVE, 123457, 123456, NAGTNNNNNCA[2:321682[",
            "2,  321682, bndV, T, ]13:123456]AGTNNNNNCAT, bndU, NEGATIVE, 242877693, 242877692, ]13:123456]AGTNNNNNCAN",
            "17, 198983, bndZ, C, CAGT., '',    POSITIVE, 198984, 198983,               NAGT.",
            "17, 198983, bndZ, C, .AGTC, '',    NEGATIVE, 80996229, 80996228,           .AGTN",
            "1,  0, bndX, N, .[13:123457[, bndV, POSITIVE, 1, 0,                        .[13:123457[",
    })
    void removingCommonBase(String chr, int pos, String id, String ref, String alt, String mateId, Strand strand, int start, int end, String expectedVcfAlt) {
        VcfConverter removingConverter = new VcfConverter(b37, VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.removingCommonBase()));
        GenomicBreakendVariant retained = vcfConverter.convertBreakend(vcfConverter.parseContig(chr), id, pos, ref, alt, mateId, "");
        GenomicBreakendVariant removed = removingConverter.convertBreakend(removingConverter.parseContig(chr), id, pos, ref, alt, mateId, "");
        // the padding base is removed, so the variant is located at the zero-length position of the break
        assertThat(removed.ref(), equalTo(""));
        assertThat(removed.strand(), equalTo(strand));
        assertThat(removed.start(), equalTo(start));
        assertThat(removed.end(), equalTo(end));
        assertThat(removed.length(), equalTo(0));
        assertThat(removed.start(), equalTo(removed.coordinates().start()));
        assertThat(removed.end(), equalTo(removed.coordinates().end()));
        // nothing else is changed
        assertThat(removed.left(), equalTo(retained.left()));
        assertThat(removed.right(), equalTo(retained.right()));
        assertThat(removed.alt(), equalTo(retained.alt()));
        assertThat(removed.changeLength(), equalTo(retained.changeLength()));
        assertThat(retained.ref().length(), equalTo(1));
        assertThat(retained.length(), equalTo(1));
        // the original ref base cannot be recovered, so the VCF fields use an 'N'
        assertThat(VcfBreakendFormatter.makePosVcfField(removed), equalTo(pos));
        assertThat(VcfBreakendFormatter.makeRefVcfField(removed), equalTo("N"));
        assertThat(VcfBreakendFormatter.makeAltVcfField(removed), equalTo(expectedVcfAlt));
    }

    @ParameterizedTest
    @CsvSource({
            // START and END are the zero-based, POSITIVE strand position of the break. The VCF base (POS or the mate
            // position) is before the break for a POSITIVE strand left or NEGATIVE strand right breakend, and after
            // the break for a NEGATIVE strand left or POSITIVE strand right breakend.
            //#STRAND CHROM  START END  STRAND CHROM  START END  REF INS   POS ALT
            "POSITIVE, 1, 3, 3,   POSITIVE, 2, 7, 7, G, '',    3, G[2:8[",
            "POSITIVE, 1, 3, 3,   NEGATIVE, 2, 8, 8, G, '',    3, G]2:8]",
            "NEGATIVE, 1, 2, 2,   POSITIVE, 2, 7, 7, C, '',    3, [2:8[G",
            "NEGATIVE, 1, 2, 2,   NEGATIVE, 2, 8, 8, C, '',    3, ]2:8]G",
            "POSITIVE, 1, 3, 3,   POSITIVE, 2, 7, 7, G, AGTC,  3, GAGTC[2:8[",
            "NEGATIVE, 1, 2, 2,   POSITIVE, 2, 7, 7, C, GACT,  3, [2:8[AGTCG",
            "POSITIVE, 1, 3, 3,   POSITIVE, 0, 0, 0, G, '',    3, G.",
            "NEGATIVE, 1, 2, 2,   POSITIVE, 0, 0, 0, C, '',    3, .G",
    })
    void makeAltVcfField(Strand leftStrand, String leftChr, int leftStart, int leftEnd,
                         Strand rightStrand, String rightChr, int rightStart, int rightEnd,
                         String ref, String inserted,
                         int expectedPos, String expected) {
        GenomicAssembly assembly = testAssembly(TestContig.of(1, 5), TestContig.of(2, 10));
        GenomicBreakend left = makeBreakend(leftStrand, leftChr, leftStart, leftEnd, assembly);
        GenomicBreakend right = makeBreakend(rightStrand, rightChr, rightStart, rightEnd, assembly);
        GenomicBreakendVariant variant = GenomicBreakendVariant.of("", left, right, ref, inserted);
        assertThat(VcfBreakendFormatter.makePosVcfField(variant), equalTo(expectedPos));
        MatcherAssert.assertThat(VcfBreakendFormatter.makeRefVcfField(variant), equalTo(left.strand() == Strand.POSITIVE ? ref : NucleotideSeq.reverseComplement(ref)));
        assertThat(VcfBreakendFormatter.makeAltVcfField(variant), equalTo(expected));
    }

    GenomicBreakend makeBreakend(Strand strand, String chr, int start, int end, GenomicAssembly assembly) {
        if (assembly.contigByName(chr) == Contig.unknown()) {
            return GenomicBreakend.unresolved(CoordinateSystem.ZERO_BASED);
        }
        return GenomicBreakend.of(assembly.contigByName(chr), "", Strand.POSITIVE, CoordinateSystem.ZERO_BASED, start, end).withStrand(strand);
    }

    private GenomicAssembly testAssembly(Contig... contigs) {
        return GenomicAssembly.of("TestAssembly", "Wookie", "9607", "Han", "3021-01-15", "GB1", "RS1", Arrays.asList(contigs));
    }
}