package org.monarchinitiative.svart.vcf;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.monarchinitiative.svart.Contig;
import org.monarchinitiative.svart.TestContig;
import org.monarchinitiative.svart.vcf.BreakendAlt.Extending;
import org.monarchinitiative.svart.vcf.BreakendAlt.Joined;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.equalTo;
import static org.junit.jupiter.api.Assertions.assertThrows;

class BreakendAltTest {

    // the virtual telomeric positions of this contig are 0 and 6
    private static final Contig CONTIG = TestContig.of(1, 5);
    private static final int POS = 3;

    //  REF  ALT     Meaning
    //  s    t[p[    piece extending to the right of p is joined after t
    //  s    t]p]    reverse comp piece extending left of p is joined after t
    //  s    ]p]t    piece extending to the left of p is joined before t
    //  s    [p[t    reverse comp piece extending right of p is joined before t
    @ParameterizedTest
    @CsvSource({
            // s  ALT              joined    inserted  mate contig  p       extending
            "C,   C[2:321682[,     AFTER_T,  '',       2,           321682, RIGHT_OF_P",
            "C,   C]2:321682],     AFTER_T,  '',       2,           321682, LEFT_OF_P",
            "C,   ]2:321682]C,     BEFORE_T, '',       2,           321682, LEFT_OF_P",
            "C,   [2:321682[C,     BEFORE_T, '',       2,           321682, RIGHT_OF_P",
            // t is s with the inserted bases on the side where the mate piece is joined
            "C,   CAGT[2:321682[,  AFTER_T,  AGT,      2,           321682, RIGHT_OF_P",
            "C,   CAGT]2:321682],  AFTER_T,  AGT,      2,           321682, LEFT_OF_P",
            "C,   ]2:321682]AGTC,  BEFORE_T, AGT,      2,           321682, LEFT_OF_P",
            "C,   [2:321682[AGTC,  BEFORE_T, AGT,      2,           321682, RIGHT_OF_P",
            "C,   CC[2:321682[,    AFTER_T,  C,        2,           321682, RIGHT_OF_P",
            "C,   [2:321682[CC,    BEFORE_T, C,        2,           321682, RIGHT_OF_P",
            "c,   cagt[2:321682[,  AFTER_T,  agt,      2,           321682, RIGHT_OF_P",
            // contig names
            "C,   C[chr2:7[,       AFTER_T,  '',       chr2,        7,      RIGHT_OF_P",
            "C,   C[chrUn_KI270435v1:7[, AFTER_T, '',  chrUn_KI270435v1, 7, RIGHT_OF_P",
            "C,   C[NC_000002.11:7[, AFTER_T, '',      NC_000002.11, 7,     RIGHT_OF_P",
            "C,   C[<ctg1>:7[,     AFTER_T,  '',       <ctg1>,      7,      RIGHT_OF_P",
            // p can be a virtual telomeric position of the mate contig
            "C,   C]2:0],          AFTER_T,  '',       2,           0,      LEFT_OF_P",
    })
    void parseMated(String s, String alt, Joined joined, String inserted, String mateContig, int p, Extending extending) {
        BreakendAlt expected = new BreakendAlt.Mated(joined, inserted, mateContig, p, extending);
        assertThat(BreakendAlt.parse(CONTIG, POS, s, alt), equalTo(expected));
    }

    @ParameterizedTest
    @CsvSource({
            // s  ALT     joined    inserted
            "C,   C.,     AFTER_T,  ''",
            "C,   .C,     BEFORE_T, ''",
            "C,   CAGT.,  AFTER_T,  AGT",
            "C,   .AGTC,  BEFORE_T, AGT",
            "C,   CC.,    AFTER_T,  C",
            "C,   .CC,    BEFORE_T, C",
    })
    void parseSingle(String s, String alt, Joined joined, String inserted) {
        BreakendAlt expected = new BreakendAlt.Single(joined, inserted);
        assertThat(BreakendAlt.parse(CONTIG, POS, s, alt), equalTo(expected));
    }

    @ParameterizedTest
    @CsvSource({
            // POS  ALT        joined    extending
            "0,     .[2:7[,    AFTER_T,  RIGHT_OF_P",
            "0,     .]2:7],    AFTER_T,  LEFT_OF_P",
            "0,     ]2:7].,    BEFORE_T, LEFT_OF_P",
            "0,     [2:7[.,    BEFORE_T, RIGHT_OF_P",
            "6,     .[2:7[,    AFTER_T,  RIGHT_OF_P",
            "6,     ]2:7].,    BEFORE_T, LEFT_OF_P",
    })
    void parseTelomeric(int pos, String alt, Joined joined, Extending extending) {
        BreakendAlt expected = new BreakendAlt.Mated(joined, "", "2", 7, extending);
        assertThat(BreakendAlt.parse(CONTIG, pos, "N", alt), equalTo(expected));
    }

    // The specification does not show a telomeric breakend with inserted bases, but it does not forbid one either.
    // The '.' is in the place of s, so it is on the side of t away from the mate piece.
    @ParameterizedTest
    @CsvSource({
            // POS  ALT           joined    inserted  extending
            "0,     .ACG[2:7[,    AFTER_T,  ACG,      RIGHT_OF_P",
            "0,     .ACG]2:7],    AFTER_T,  ACG,      LEFT_OF_P",
            "0,     ]2:7]ACG.,    BEFORE_T, ACG,      LEFT_OF_P",
            "0,     [2:7[ACG.,    BEFORE_T, ACG,      RIGHT_OF_P",
            "6,     .A[2:7[,      AFTER_T,  A,        RIGHT_OF_P",
            "6,     ]2:7]A.,      BEFORE_T, A,        LEFT_OF_P",
            "6,     .acg[2:7[,    AFTER_T,  acg,      RIGHT_OF_P",
    })
    void parseTelomericWithInsertedBases(int pos, String alt, Joined joined, String inserted, Extending extending) {
        BreakendAlt expected = new BreakendAlt.Mated(joined, inserted, "2", 7, extending);
        assertThat(BreakendAlt.parse(CONTIG, pos, "N", alt), equalTo(expected));
    }

    @ParameterizedTest
    @CsvSource({
            "1, .[2:7[",
            "3, .[2:7[",
            "5, ]2:7].",
            "7, ]2:7].",
            "3, .ACG[2:7[",
            "3, ]2:7]ACG.",
    })
    void parseTelomericThrowsWhenNotAtTelomericPosition(int pos, String alt) {
        IllegalArgumentException e = assertThrows(IllegalArgumentException.class, () -> BreakendAlt.parse(CONTIG, pos, "N", alt));
        assertThat(e.getMessage(), equalTo("Invalid breakend alt `" + alt + "`. A '.' can only replace the ref base at the telomeric positions 0 or 6 of contig 1 but position was " + pos));
    }

    @ParameterizedTest
    @CsvSource({
            // not one of the six forms
            "C,  C,          Invalid breakend alt record C",
            "C,  <BND>,      Invalid breakend alt record <BND>",
            "C,  C(2:7[,     Invalid breakend alt record C(2:7[",
            "C,  C[2:A[,     Invalid breakend alt record C[2:A[",
            "C,  C[2:[,      Invalid breakend alt record C[2:[",
            "C,  C[:7[,      Invalid breakend alt record C[:7[",
            "C,  C[2:7,      Invalid breakend alt record C[2:7",
            "C,  C?[2:7[,    Invalid breakend alt record C?[2:7[",
            "C,  C.[2:7[,    Invalid breakend alt record C.[2:7[",
            // a '.' is only in the place of s, which is on the side of t away from the mate piece
            "C,  ACG.[2:7[,  Invalid breakend alt record ACG.[2:7[",
            "C,  [2:7[.ACG,  Invalid breakend alt record [2:7[.ACG",
            "C,  A.G[2:7[,   Invalid breakend alt record A.G[2:7[",
            "C,  ..[2:7[,    Invalid breakend alt record ..[2:7[",
            "C,  ..A[2:7[,   Invalid breakend alt record ..A[2:7[",
            "C,  .A.[2:7[,   Invalid breakend alt record .A.[2:7[",
            "C,  ..,         Invalid breakend alt record ..",
            "C,  C..,        Invalid breakend alt record C..",
            "C,  .C.,        Invalid breakend alt record .C.",
            "C,  C?.,        Invalid breakend alt record C?.",
            "C,  .,          Invalid breakend alt record .",
            // t on both sides
            "C,  C[2:7[G,    Sequence present both at the beginning (`C`) and the end (`G`) of alt field",
            "C,  .[2:7[.,    Sequence present both at the beginning (`.`) and the end (`.`) of alt field",
            "C,  .A[2:7[G.,  Sequence present both at the beginning (`.A`) and the end (`G.`) of alt field",
            // brackets which do not agree
            "C,  C[2:7],     Invalid bracket orientation in `C[2:7]`",
            "C,  ]2:7[C,     Invalid bracket orientation in `]2:7[C`",
            // t does not contain s on the side away from the mate piece
            "C,  G[2:7[,     Invalid breakend alt `G[2:7[`. No matching ref allele `C` at beginning or end of alt sequence",
            "C,  GC[2:7[,    Invalid breakend alt `GC[2:7[`. No matching ref allele `C` at beginning or end of alt sequence",
            "C,  [2:7[CG,    Invalid breakend alt `[2:7[CG`. No matching ref allele `C` at beginning or end of alt sequence",
            "C,  c[2:7[,     Invalid breakend alt `c[2:7[`. No matching ref allele `C` at beginning or end of alt sequence",
            "C,  [2:7[,      Invalid breakend alt `[2:7[`. No matching ref allele `C` at beginning or end of alt sequence",
            "C,  G.,         Invalid breakend alt `G.`. No matching ref allele `C` at beginning or end of alt sequence",
            "C,  .G,         Invalid breakend alt `.G`. No matching ref allele `C` at beginning or end of alt sequence",
            "C,  GC.,        Invalid breakend alt `GC.`. No matching ref allele `C` at beginning or end of alt sequence",
            "C,  .CG,        Invalid breakend alt `.CG`. No matching ref allele `C` at beginning or end of alt sequence",
    })
    void parseThrowsForInvalidAlt(String s, String alt, String message) {
        IllegalArgumentException e = assertThrows(IllegalArgumentException.class, () -> BreakendAlt.parse(CONTIG, POS, s, alt));
        assertThat(e.getMessage(), equalTo(message));
    }

    @ParameterizedTest
    @CsvSource({
            // POS  s  ALT
            "3,     C, C[2:321682[",
            "3,     C, C]2:321682]",
            "3,     C, ]2:321682]C",
            "3,     C, [2:321682[C",
            "3,     C, CAGT[2:321682[",
            "3,     C, CAGT]2:321682]",
            "3,     C, ]2:321682]AGTC",
            "3,     C, [2:321682[AGTC",
            "3,     C, C[chrUn_KI270435v1:7[",
            "3,     C, C.",
            "3,     C, .C",
            "3,     C, CAGT.",
            "3,     C, .AGTC",
            // telomeric
            "0,     N, .[2:7[",
            "0,     N, .]2:7]",
            "6,     N, ]2:7].",
            "6,     N, [2:7[.",
            // telomeric with inserted bases
            "0,     N, .ACG[2:7[",
            "0,     N, .ACG]2:7]",
            "6,     N, ]2:7]ACG.",
            "6,     N, [2:7[ACG.",
    })
    void formatIsTheReverseOfParse(int pos, String s, String alt) {
        BreakendAlt breakendAlt = BreakendAlt.parse(CONTIG, pos, s, alt);
        assertThat(breakendAlt.format(CONTIG, pos, s), equalTo(alt));
    }

    @ParameterizedTest
    @CsvSource({
            // joined   inserted  extending   expected
            "AFTER_T,   '',       RIGHT_OF_P, C[2:7[",
            "AFTER_T,   '',       LEFT_OF_P,  C]2:7]",
            "BEFORE_T,  '',       LEFT_OF_P,  ]2:7]C",
            "BEFORE_T,  '',       RIGHT_OF_P, [2:7[C",
            "AFTER_T,   AGT,      RIGHT_OF_P, CAGT[2:7[",
            "BEFORE_T,  AGT,      RIGHT_OF_P, [2:7[AGTC",
    })
    void formatMated(Joined joined, String inserted, Extending extending, String expected) {
        BreakendAlt breakendAlt = new BreakendAlt.Mated(joined, inserted, "2", 7, extending);
        assertThat(breakendAlt.format(CONTIG, POS, "C"), equalTo(expected));
    }

    @ParameterizedTest
    @CsvSource({
            // joined   inserted  expected
            "AFTER_T,   '',       C.",
            "BEFORE_T,  '',       .C",
            "AFTER_T,   AGT,      CAGT.",
            "BEFORE_T,  AGT,      .AGTC",
    })
    void formatSingle(Joined joined, String inserted, String expected) {
        BreakendAlt breakendAlt = new BreakendAlt.Single(joined, inserted);
        assertThat(breakendAlt.format(CONTIG, POS, "C"), equalTo(expected));
    }

    @ParameterizedTest
    @CsvSource({
            // POS  joined    expected
            "0,     AFTER_T,  .[2:7[",
            "0,     BEFORE_T, [2:7[.",
            "6,     AFTER_T,  .[2:7[",
            "6,     BEFORE_T, [2:7[.",
            // the first and last bases of the contig are not telomeric positions
            "1,     AFTER_T,  N[2:7[",
            "5,     BEFORE_T, [2:7[N",
    })
    void formatMatedWritesDotInPlaceOfRefAtTelomericPosition(int pos, Joined joined, String expected) {
        BreakendAlt breakendAlt = new BreakendAlt.Mated(joined, "", "2", 7, Extending.RIGHT_OF_P);
        assertThat(breakendAlt.format(CONTIG, pos, "N"), equalTo(expected));
    }

    @ParameterizedTest
    @CsvSource({
            // POS  joined    expected
            "0,     AFTER_T,  .ACG[2:7[",
            "0,     BEFORE_T, [2:7[ACG.",
            "6,     AFTER_T,  .ACG[2:7[",
            "6,     BEFORE_T, [2:7[ACG.",
    })
    void formatMatedWithInsertedBasesAtTelomericPosition(int pos, Joined joined, String expected) {
        BreakendAlt breakendAlt = new BreakendAlt.Mated(joined, "ACG", "2", 7, Extending.RIGHT_OF_P);
        assertThat(breakendAlt.format(CONTIG, pos, "N"), equalTo(expected));
    }

    @ParameterizedTest
    @CsvSource({
            "0, AFTER_T,  N.",
            "6, BEFORE_T, .N",
    })
    void formatSingleKeepsRefAtTelomericPosition(int pos, Joined joined, String expected) {
        BreakendAlt breakendAlt = new BreakendAlt.Single(joined, "");
        assertThat(breakendAlt.format(CONTIG, pos, "N"), equalTo(expected));
    }

    @ParameterizedTest
    @CsvSource({
            "C[2:7[,              2",
            "]chr13:123456]T,     chr13",
            "[chrUn_KI270435v1:92984[N, chrUn_KI270435v1",
            ".[13:123457[,        13",
            ".ACG[13:123457[,     13",
            "]13:123457]ACG.,     13",
            "C.,                  ''",
            ".C,                  ''",
            "<BND>,               ''",
            "C,                   ''",
    })
    void mateContig(String alt, String expected) {
        assertThat(BreakendAlt.mateContig(alt), equalTo(expected));
    }

    @Test
    void extendingBracket() {
        assertThat(Extending.RIGHT_OF_P.bracket(), equalTo('['));
        assertThat(Extending.LEFT_OF_P.bracket(), equalTo(']'));
    }

    @Test
    void extendingOfBrackets() {
        assertThat(Extending.ofBrackets('[', '[', "C[2:7["), equalTo(Extending.RIGHT_OF_P));
        assertThat(Extending.ofBrackets(']', ']', "C]2:7]"), equalTo(Extending.LEFT_OF_P));
    }

    @ParameterizedTest
    @CsvSource({
            "[, ], C[2:7]",
            "], [, C]2:7[",
    })
    void extendingOfBracketsThrowsWhenBracketsDoNotAgree(char open, char close, String alt) {
        IllegalArgumentException e = assertThrows(IllegalArgumentException.class, () -> Extending.ofBrackets(open, close, alt));
        assertThat(e.getMessage(), equalTo("Invalid bracket orientation in `" + alt + '`'));
    }
}
