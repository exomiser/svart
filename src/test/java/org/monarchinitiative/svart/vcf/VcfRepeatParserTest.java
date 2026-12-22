package org.monarchinitiative.svart.vcf;

import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import org.monarchinitiative.svart.Contig;
import org.monarchinitiative.svart.Coordinates;
import org.monarchinitiative.svart.CountConfidenceInterval;
import org.monarchinitiative.svart.GenomicRepeatVariant;
import org.monarchinitiative.svart.Strand;
import org.monarchinitiative.svart.VariantType;
import org.monarchinitiative.svart.assembly.GenomicAssembly;
import org.monarchinitiative.svart.sequence.RepeatAllele;
import org.monarchinitiative.svart.sequence.RepeatSequence;
import org.monarchinitiative.svart.sequence.VariantTrimmer;
import org.monarchinitiative.svart.vcf.VcfRepeatParser.VcfRepeat;

import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.function.Function;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.*;
import static org.junit.jupiter.api.Assertions.assertThrows;

class VcfRepeatParserTest {

    private static final String CNV_TR = "<CNV:TR>";

    private static Function<String, List<String>> info(String info) {
        return VcfConverter.parseInfo(info)::get;
    }

    /**
     * Examples from the tandem repeats section of the VCF 4.4 and 4.5 specifications.
     */
    @Nested
    class CnvTr {

        @Test
        void vcf45Example() {
            // chr1 100 cnv_notation T <CNV:TR>,<CNV:TR> . . SVLEN=30,30;CN=3,0.9666;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12
            List<String> alts = List.of(CNV_TR, CNV_TR);
            Function<String, List<String>> info = info("SVLEN=30,30;CN=3,0.9666;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12");

            VcfRepeat first = VcfRepeatParser.parseCnvTr(100, alts, 0, info);
            assertThat(first.end(), equalTo(130));
            assertThat(first.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 30))));

            VcfRepeat second = VcfRepeatParser.parseCnvTr(100, alts, 1, info);
            assertThat(second.end(), equalTo(130));
            assertThat(second.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 5), RepeatSequence.of("CA", 1), RepeatSequence.of("CAG", 4))));
        }

        @Test
        void vcf44ExampleHasBothEndAndSvlen() {
            // chr1 100 cnv_notation T <CNV:TR>,<CNV:TR> . . END=130;SVLEN=30,30;CN=3,0.9666;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12
            List<String> alts = List.of(CNV_TR, CNV_TR);
            Function<String, List<String>> info = info("END=130;SVLEN=30,30;CN=3,0.9666;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12");
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 0, info), equalTo(new VcfRepeat(130, RepeatAllele.of(RepeatSequence.of("CAG", 30)))));
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 1, info).end(), equalTo(130));
        }

        @Test
        void endIsUsedWhenThereIsNoSvlen() {
            VcfRepeat repeat = VcfRepeatParser.parseCnvTr(100, List.of(CNV_TR), 0, info("END=130;RUS=CAG;RUC=30"));
            assertThat(repeat, equalTo(new VcfRepeat(130, RepeatAllele.of(RepeatSequence.of("CAG", 30)))));
        }

        @Test
        void svlenIsTheLengthOfTheAlleleBeingRead() {
            // the END of a VCF 4.4 record is that of the longest variant described by the record
            List<String> alts = List.of(CNV_TR, CNV_TR);
            Function<String, List<String>> info = info("END=160;SVLEN=30,60;RUS=CAG,CAG;RUC=20,40");
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 0, info).end(), equalTo(130));
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 1, info).end(), equalTo(160));
        }

        @Test
        void unknownHighestUnitCount() {
            // chr1 100 . T <CNV:TR> . . SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,.
            VcfRepeat repeat = VcfRepeatParser.parseCnvTr(100, List.of(CNV_TR), 0, info("SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,."));
            assertThat(repeat.end(), equalTo(130));
            assertThat(repeat.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 65, CountConfidenceInterval.unbounded(-15)))));
        }

        @Test
        void unitLengthOnly() {
            // chr1 1000000 . T <CNV:TR> . . SVLEN=20000;CN=1.25;RUL=10000;RUC=5;RUB=10000,10500,11000,11500,12000
            VcfRepeat repeat = VcfRepeatParser.parseCnvTr(1000000, List.of(CNV_TR), 0, info("SVLEN=20000;CN=1.25;RUL=10000;RUC=5;RUB=10000,10500,11000,11500,12000"));
            assertThat(repeat.end(), equalTo(1020000));
            assertThat(repeat.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.ofUnitLength(10000, 5))));
        }

        @Test
        void allTheFieldsOfARepeatSequence() {
            // "if a <CNV:TR> allele sequence is (CAG)10(TG)7(CAGG)3, the RN for that ALT allele would be 3, the RUS
            // CAG,TG,CAGG, the RUL 3,2,4, the RUC 10,7,3 and the RB 30,14,12"
            VcfRepeat repeat = VcfRepeatParser.parseCnvTr(100, List.of(CNV_TR), 0, info("SVLEN=30;RN=3;RUS=CAG,TG,CAGG;RUL=3,2,4;RUC=10,7,3;RB=30,14,12"));
            assertThat(repeat.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 10), RepeatSequence.of("TG", 7), RepeatSequence.of("CAGG", 3))));
        }

        @Test
        void repeatNumberIsZeroForOtherAllelesWhenMissing() {
            // "If this field is missing, the RN for each <CNV:TR> allele is assumed to be 1 and 0 otherwise."
            List<String> alts = List.of("TCAG", CNV_TR, "<DEL>", CNV_TR);
            Function<String, List<String>> info = info("SVLEN=.,30,30,30;RUS=CAG,GAA;RUC=30,12");
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 1, info).repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 30))));
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 3, info).repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("GAA", 12))));
        }

        @Test
        void missingRepeatNumberIsZero() {
            // "the missing value '.' should be treated as 0"
            List<String> alts = List.of("TCAG", CNV_TR);
            Function<String, List<String>> info = info("SVLEN=.,30;RN=.,2;RUS=CAG,CCG;RUC=30,7");
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 1, info).repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 30), RepeatSequence.of("CCG", 7))));
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', value = {
                // INFO                              | count | lower | upper (blank for unbounded)
                "RUS=CAG;RUC=65                      | 65    | 0     | 0",
                "RUS=CAG;RUC=65;CIRUC=-15,10         | 65    | -15   | 10",
                "RUS=CAG;RUC=65;CIRUC=-15,.          | 65    | -15   |",
                "RUS=CAG;RUC=65;CIRUC=0,.            | 65    | 0     |",
                "RUS=CAG;RUC=65;CIRUC=.,10           | 65    | 0     | 10",
                // both bounds missing is no confidence interval
                "RUS=CAG;RUC=65;CIRUC=.,.            | 65    | 0     | 0",
                "RUS=CAG;RUC=65;CIRUC=.              | 65    | 0     | 0",
                // the RUC is a float, which is rounded to the nearest unit
                "RUS=CAG;RUC=65.4                    | 65    | 0     | 0",
                "RUS=CAG;RUC=65.5                    | 66    | 0     | 0",
                // the bounds are rounded outwards: 65.4 - 15.2 = 50.2 and 65.4 + 10.1 = 75.5
                "RUS=CAG;RUC=65.4;CIRUC=-15.2,10.1   | 65    | -15   | 11",
                "RUS=CAG;RUC=65.6;CIRUC=0,0          | 66    | -1    | 0",
                // the unit count is taken from the bases when there is no RUC
                "RUS=CAG;RB=195                      | 65    | 0     | 0",
                "RUS=CAG;RB=196                      | 65    | 0     | 0",
                "RUS=CAG;RB=195;CIRB=-45,30          | 65    | -15   | 10",
                "RUS=CAG;RB=195;CIRB=-45,.           | 65    | -15   |",
                "RUS=CAG;RB=195;CIRB=-44,31          | 65    | -15   | 11",
                // the RUC is used in preference to the RB
                "RUS=CAG;RUC=65;RB=190;CIRB=-45,30   | 65    | 0     | 0",
                // a lower bound cannot give a negative count
                "RUS=CAG;RUC=5;CIRUC=-15,2           | 5     | -5    | 2",
        })
        void unitCountAndConfidenceInterval(String info, int count, int lower, Integer upper) {
            VcfRepeat repeat = VcfRepeatParser.parseCnvTr(100, List.of(CNV_TR), 0, info("SVLEN=30;" + info.strip()));
            CountConfidenceInterval expected = upper == null ? CountConfidenceInterval.unbounded(lower) : CountConfidenceInterval.of(lower, upper);
            assertThat(repeat.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", count, expected))));
        }

        @Test
        void confidenceIntervalsOfEachAllele() {
            List<String> alts = List.of(CNV_TR, CNV_TR);
            Function<String, List<String>> info = info("SVLEN=30,30;RN=1,2;RUS=CAG,CAG,CCG;RUC=12,65,7;CIRUC=.,.,-15,.,-1,1");
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 0, info).repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 12))));
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 1, info).repeatAllele(), equalTo(RepeatAllele.of(
                    RepeatSequence.of("CAG", 65, CountConfidenceInterval.unbounded(-15)),
                    RepeatSequence.of("CCG", 7, CountConfidenceInterval.of(-1, 1)))));
        }

        @Test
        void recordWithManyAlleles() {
            // a record with several samples will often have several alt alleles, each sample having up to two of them
            List<String> alts = List.of(CNV_TR, CNV_TR, CNV_TR, CNV_TR);
            Function<String, List<String>> info = info("SVLEN=30,30,30,30;RN=1,3,1,2;RUS=CAG,CAG,CA,CAG,CAG,CAG,CCG;RUC=30,5,1,4,65,12,7;CIRUC=.,.,.,.,.,.,.,.,-15,.,.,.,-1,1");
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 0, info).repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 30))));
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 1, info).repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 5), RepeatSequence.of("CA", 1), RepeatSequence.of("CAG", 4))));
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 2, info).repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 65, CountConfidenceInterval.unbounded(-15)))));
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 3, info).repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("CAG", 12), RepeatSequence.of("CCG", 7, CountConfidenceInterval.of(-1, 1)))));
        }

        @Test
        void recordWithOtherKindsOfAllele() {
            // alleles found in merged or gVCF records, none of which have repeat sequences
            List<String> alts = List.of("*", CNV_TR, "<*>", "<NON_REF>", CNV_TR);
            Function<String, List<String>> info = info("SVLEN=.,30,.,.,30;RUS=CAG,GAA;RUC=30,12");
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 1, info), equalTo(new VcfRepeat(130, RepeatAllele.of(RepeatSequence.of("CAG", 30)))));
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 4, info), equalTo(new VcfRepeat(130, RepeatAllele.of(RepeatSequence.of("GAA", 12)))));
            assertThat(VcfRepeatParser.parse(100, alts, 4, info), equalTo(new VcfRepeat(130, RepeatAllele.of(RepeatSequence.of("GAA", 12)))));
        }

        @Test
        void recordSplitByAlleleCannotBeRead() {
            // chr1 100 . T <CNV:TR>,<CNV:TR> . . SVLEN=30,30;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12
            // when split into a record for each allele the SVLEN and RN are split, but the other fields cannot be
            Exception first = assertThrows(IllegalArgumentException.class, () -> VcfRepeatParser.parseCnvTr(100, List.of(CNV_TR), 0, info("SVLEN=30;RUS=CAG,CAG,CA,CAG;RN=1;RB=90,15,2,12")));
            assertThat(first.getMessage(), equalTo("Expected 1 values for RUS but found 4 [CAG, CAG, CA, CAG]"));
            Exception second = assertThrows(IllegalArgumentException.class, () -> VcfRepeatParser.parseCnvTr(100, List.of(CNV_TR), 0, info("SVLEN=30;RUS=CAG,CAG,CA,CAG;RN=3;RB=90,15,2,12")));
            assertThat(second.getMessage(), equalTo("Expected 3 values for RUS but found 4 [CAG, CAG, CA, CAG]"));
        }

        @Test
        void svlenWithASingleValue() {
            // SVLEN had a single value before VCF 4.4
            List<String> alts = List.of(CNV_TR, CNV_TR);
            assertThat(VcfRepeatParser.parseCnvTr(100, alts, 1, info("SVLEN=30;RUS=CAG,CAG;RUC=20,40")).end(), equalTo(130));
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', value = {
                "SVLEN=30;RUC=30                     | RUS or RUL must be specified for each <CNV:TR> repeat sequence",
                "SVLEN=30;RUS=CAG                    | RUC or RB must be specified for each <CNV:TR> repeat sequence in order to determine the repeat unit count",
                "RUS=CAG;RUC=30                      | SVLEN or END must be specified for a <CNV:TR> allele",
                "SVLEN=-30;RUS=CAG;RUC=30            | Illegal SVLEN -30. The SVLEN of a <CNV:TR> allele is the length of the repeat tract in the reference",
                "SVLEN=30;RUS=CAG;RUL=4;RUC=30       | RUL 4 does not match the length of RUS CAG",
                "SVLEN=30;RUS=CAG,CCG;RUC=30         | Expected 1 values for RUS but found 2 [CAG, CCG]",
                "SVLEN=30;RUS=CAG;RUC=30;CIRUC=-15   | Expected 2 values for CIRUC but found 1 [-15]",
                "SVLEN=30;RN=1,1;RUS=CAG;RUC=30      | Expected 1 values for RN but found 2 [1, 1]",
                "SVLEN=30;RN=0;RUS=CAG;RUC=30        | RN of 0 for alt allele 0. A <CNV:TR> allele requires at least one repeat sequence",
                "SVLEN=30;RUS=CAG;RUC=many           | Illegal RUC value 'many'. Expected a number",
                "SVLEN=thirty;RUS=CAG;RUC=30         | Illegal SVLEN value 'thirty'. Expected an integer",
                "SVLEN=30;RUL=0;RB=30                | Illegal RUL 0. A repeat unit must have at least one base",
        })
        void illegalInfo(String info, String message) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> VcfRepeatParser.parseCnvTr(100, List.of(CNV_TR), 0, info(info.strip())));
            assertThat(exception.getMessage(), equalTo(message.strip()));
        }

        @ParameterizedTest
        @ValueSource(strings = {"<STR30>", "<DEL>", "<CNV>", "TCAG"})
        void rejectsOtherAlleles(String alt) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> VcfRepeatParser.parseCnvTr(100, List.of(alt), 0, info("SVLEN=30;RUS=CAG;RUC=30")));
            assertThat(exception.getMessage(), equalTo("Illegal alt allele '" + alt + "'. Expected <CNV:TR>"));
        }

        @Test
        void fieldsNotPresentCanBeNullOrEmpty() {
            Map<String, List<String>> fields = Map.of("SVLEN", List.of("30"), "RUS", List.of("CAG"), "RUC", List.of("30"));
            VcfRepeat expected = new VcfRepeat(130, RepeatAllele.of(RepeatSequence.of("CAG", 30)));
            assertThat(VcfRepeatParser.parseCnvTr(100, List.of(CNV_TR), 0, fields::get), equalTo(expected));
            assertThat(VcfRepeatParser.parseCnvTr(100, List.of(CNV_TR), 0, key -> fields.getOrDefault(key, List.of())), equalTo(expected));
        }
    }

    @Nested
    class ExpansionHunter {

        // From the ExpansionHunter documentation:
        // chr9 27573526 . C <STR2>,<STR349> . PASS SVTYPE=STR;END=27573544;REF=3;RL=18;RU=GGCCCC;REPID=ALS
        //     GT:SO:CN:CI:AD_SP:AD_FL:AD_IR 1/2:SPANNING/INREPEAT:2/349:2-2/323-376:19/0:3/6:0/459
        private final Function<String, List<String>> c9orf72 = info("SVTYPE=STR;END=27573544;REF=3;RL=18;RU=GGCCCC;REPID=ALS");

        @Test
        void documentationExample() {
            assertThat(VcfRepeatParser.parseExpansionHunter("<STR2>", c9orf72), equalTo(new VcfRepeat(27573544, RepeatAllele.of(RepeatSequence.of("GGCCCC", 2)))));
            assertThat(VcfRepeatParser.parseExpansionHunter("<STR349>", c9orf72), equalTo(new VcfRepeat(27573544, RepeatAllele.of(RepeatSequence.of("GGCCCC", 349)))));
        }

        @Test
        void documentationExampleWithConfidenceInterval() {
            VcfRepeat spanning = VcfRepeatParser.parseExpansionHunter("<STR2>", c9orf72, "2/349", "2-2/323-376");
            assertThat(spanning.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("GGCCCC", 2))));
            assertThat(spanning.repeatAllele().repeatSequences().get(0).isPrecise(), equalTo(true));

            VcfRepeat inRepeat = VcfRepeatParser.parseExpansionHunter("<STR349>", c9orf72, "2/349", "2-2/323-376");
            assertThat(inRepeat.end(), equalTo(27573544));
            RepeatSequence expanded = inRepeat.repeatAllele().repeatSequences().get(0);
            assertThat(expanded, equalTo(RepeatSequence.of("GGCCCC", 349, CountConfidenceInterval.of(-26, 27))));
            assertThat(expanded.minUnitCount(), equalTo(323));
            assertThat(expanded.maxUnitCount(), equalTo(376));
        }

        @Test
        void exampleOutputFile() {
            // chr1 2005 . C <STR2>,<STR10> . PASS END=2008;REF=1;RL=3;RU=CAG;VARID=SNV_AND_STR_chr1:2005-2008;REPID=SNV_AND_STR_chr1:2005-2008
            //     GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR:LC 1/2:SPANNING/SPANNING:2/10:2-2/10-10:47/35:5/20:0/0:99.648649
            Function<String, List<String>> info = info("END=2008;REF=1;RL=3;RU=CAG;VARID=SNV_AND_STR_chr1:2005-2008;REPID=SNV_AND_STR_chr1:2005-2008");
            assertThat(VcfRepeatParser.parseExpansionHunter("<STR10>", info, "2/10", "2-2/10-10"), equalTo(new VcfRepeat(2008, RepeatAllele.of(RepeatSequence.of("CAG", 10)))));
        }

        @ParameterizedTest
        @CsvSource(delimiter = ';', value = {
                // ALT    ; REPCN  ; REPCI         ; lower ; upper
                // homozygous, where the widest interval is used
                "<STR10>  ; 10/10  ; 10-10/9-12    ; -1    ; 2",
                "<STR10>  ; 10/10  ; 8-11/9-12     ; -2    ; 2",
                // phased
                "<STR58>  ; 33|58  ; 33-33|52-71   ; -6    ; 13",
                // hemizygous
                "<STR58>  ; 58     ; 52-71         ; -6    ; 13",
                // the sample does not have the allele
                "<STR58>  ; 33/40  ; 33-33/38-44   ; 0     ; 0",
                // missing values
                "<STR58>  ; .      ; .             ; 0     ; 0",
                "<STR58>  ; ./.    ; ./.           ; 0     ; 0",
                "<STR58>  ; 58/.   ; 52-71/.       ; -6    ; 13",
        })
        void confidenceIntervalOfTheSample(String alt, String repcn, String repci, int lower, int upper) {
            int count = Integer.parseInt(alt.strip().substring(4, alt.strip().length() - 1));
            VcfRepeat repeat = VcfRepeatParser.parseExpansionHunter(alt.strip(), c9orf72, repcn.strip(), repci.strip());
            assertThat(repeat.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("GGCCCC", count, CountConfidenceInterval.of(lower, upper)))));
        }

        @Test
        void multiSampleRecord() {
            // FORMAT          proband                mother                 father
            // GT:REPCN:REPCI  1/2:2/349:2-2/323-376  0/2:3/349:3-3/310-360  0/1:3/2:3-3/2-2
            List<String> repcn = List.of("2/349", "3/349", "3/2");
            List<String> repci = List.of("2-2/323-376", "3-3/310-360", "3-3/2-2");

            // the interval containing those of the proband (323-376) and the mother (310-360)
            VcfRepeat expanded = VcfRepeatParser.parseExpansionHunter("<STR349>", c9orf72, repcn, repci);
            assertThat(expanded, equalTo(new VcfRepeat(27573544, RepeatAllele.of(RepeatSequence.of("GGCCCC", 349, CountConfidenceInterval.of(-39, 27))))));
            assertThat(expanded.repeatAllele().repeatSequences().get(0).minUnitCount(), equalTo(310));
            assertThat(expanded.repeatAllele().repeatSequences().get(0).maxUnitCount(), equalTo(376));

            // found in the proband and the father, both of which are precise
            VcfRepeat normal = VcfRepeatParser.parseExpansionHunter("<STR2>", c9orf72, repcn, repci);
            assertThat(normal.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("GGCCCC", 2))));
        }

        @Test
        void multiSampleRecordUsingTheFieldsOfOneSample() {
            // the same allele has a different confidence interval in each sample
            VcfRepeat proband = VcfRepeatParser.parseExpansionHunter("<STR349>", c9orf72, "2/349", "2-2/323-376");
            assertThat(proband.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("GGCCCC", 349, CountConfidenceInterval.of(-26, 27)))));
            VcfRepeat mother = VcfRepeatParser.parseExpansionHunter("<STR349>", c9orf72, "3/349", "3-3/310-360");
            assertThat(mother.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("GGCCCC", 349, CountConfidenceInterval.of(-39, 11)))));
            // a sample without the allele does not have a confidence interval for it
            VcfRepeat father = VcfRepeatParser.parseExpansionHunter("<STR349>", c9orf72, "3/2", "3-3/2-2");
            assertThat(father.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("GGCCCC", 349))));
        }

        @Test
        void multiSampleRecordWithMissingSamples() {
            List<String> repcn = List.of(".", "./.", "3/349", "");
            List<String> repci = List.of(".", "./.", "3-3/310-360", "");
            VcfRepeat repeat = VcfRepeatParser.parseExpansionHunter("<STR349>", c9orf72, repcn, repci);
            assertThat(repeat.repeatAllele(), equalTo(RepeatAllele.of(RepeatSequence.of("GGCCCC", 349, CountConfidenceInterval.of(-39, 11)))));
            // no samples
            assertThat(VcfRepeatParser.parseExpansionHunter("<STR349>", c9orf72, List.of(), List.of()), equalTo(VcfRepeatParser.parseExpansionHunter("<STR349>", c9orf72)));
        }

        @Test
        void multiSampleRecordRequiresTheFieldsOfEachSample() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> VcfRepeatParser.parseExpansionHunter("<STR349>", c9orf72, List.of("2/349", "3/349"), List.of("2-2/323-376")));
            assertThat(exception.getMessage(), equalTo("REPCN and REPCI must be provided for the same number of samples but found 2 and 1"));
        }

        @ParameterizedTest
        @ValueSource(strings = {"<STR>", "<STRX>", "<CNV:TR>", "<DEL>", "GGCCCC"})
        void rejectsOtherAlleles(String alt) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> VcfRepeatParser.parseExpansionHunter(alt, c9orf72));
            assertThat(exception.getMessage(), equalTo("Illegal alt allele '" + alt + "'. Expected <STRn> where n is the number of repeat units"));
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', value = {
                "SVTYPE=STR;END=27573544;REF=3;RL=18   | RU must be specified for a <STRn> allele",
                "SVTYPE=STR;REF=3;RL=18;RU=GGCCCC      | END must be specified for a <STRn> allele",
                "SVTYPE=STR;END=here;RU=GGCCCC         | Illegal END value 'here'. Expected an integer",
        })
        void illegalInfo(String info, String message) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> VcfRepeatParser.parseExpansionHunter("<STR349>", info(info.strip())));
            assertThat(exception.getMessage(), equalTo(message.strip()));
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', value = {
                "2/349  | 2-2          | REPCN '2/349' and REPCI '2-2' must have the same number of alleles",
                "2/349  | 2-2/323      | Illegal REPCI value '323'. Expected the lowest and highest counts e.g. 323-376",
                "2/349  | 2-2/low-high | Illegal REPCI value 'low'. Expected an integer",
        })
        void illegalGenotypeFields(String repcn, String repci, String message) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> VcfRepeatParser.parseExpansionHunter("<STR349>", c9orf72, repcn.strip(), repci.strip()));
            assertThat(exception.getMessage(), equalTo(message.strip()));
        }
    }

    @Nested
    class Parse {

        @Test
        void choosesTheFormatFromTheAllele() {
            VcfRepeat cnvTr = VcfRepeatParser.parse(100, List.of(CNV_TR), 0, info("SVLEN=30;RUS=CAG;RUC=30"));
            assertThat(cnvTr, equalTo(new VcfRepeat(130, RepeatAllele.of(RepeatSequence.of("CAG", 30)))));

            VcfRepeat expansionHunter = VcfRepeatParser.parse(27573526, List.of("<STR2>", "<STR349>"), 1, info("SVTYPE=STR;END=27573544;REF=3;RL=18;RU=GGCCCC;REPID=ALS"));
            assertThat(expansionHunter, equalTo(new VcfRepeat(27573544, RepeatAllele.of(RepeatSequence.of("GGCCCC", 349)))));
        }

        @ParameterizedTest
        @ValueSource(strings = {"<DEL>", "<CNV>", "<INS>", "TCAG", "T[2:321682["})
        void rejectsOtherAlleles(String alt) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> VcfRepeatParser.parse(100, List.of(alt), 0, info("SVLEN=30;RUS=CAG;RUC=30")));
            assertThat(exception.getMessage(), equalTo("Unsupported tandem repeat alt allele '" + alt + "'. Expected <CNV:TR> or <STRn>"));
        }
    }

    @Nested
    class Conversion {

        private final GenomicAssembly b37 = GenomicAssembly.readAssembly(Path.of("src/test/resources/GCF_000001405.25_GRCh37.p13_assembly_report.txt"));
        private final VcfConverter converter = new VcfConverter(b37, VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.removingCommonBase()));

        @Test
        void cnvTr() {
            // chr1 100 . T <CNV:TR> . . SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,.
            Contig chr1 = converter.parseContig("chr1");
            VcfRepeat repeat = VcfRepeatParser.parse(100, List.of(CNV_TR), 0, info("SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,."));
            GenomicRepeatVariant variant = converter.convertRepeat(chr1, "", 100, repeat.end(), "T", CNV_TR, repeat.repeatAllele());
            assertThat(variant.start(), equalTo(101));
            assertThat(variant.end(), equalTo(130));
            assertThat(variant.variantType(), equalTo(VariantType.CNV_TR));
            assertThat(variant.referenceLength(), equalTo(30));
            assertThat(variant.changeLength(), equalTo(165));
            assertThat(variant.minChangeLength(), equalTo(120));
            assertThat(variant.maxChangeLength(), equalTo(CountConfidenceInterval.UNBOUNDED));
        }

        @Test
        void readmeExample() {
            VcfConverter vcfConverter = new VcfConverter(b37, VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.retainingCommonBase()));
            Contig chr1 = b37.contigById(1);
            // chr1	100	.	T	<CNV:TR>	.	.	SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,.
            Map<String, List<String>> info = VcfConverter.parseInfo("SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,.");
            VcfRepeat repeat = VcfRepeatParser.parse(100, List.of("<CNV:TR>"), 0, info::get);
            GenomicRepeatVariant str = vcfConverter.convertRepeat(vcfConverter.parseContig("chr1"), "", 100, repeat.end(), "T", "<CNV:TR>", repeat.repeatAllele());

            RepeatAllele cag = RepeatAllele.of(RepeatSequence.of("CAG", 65, CountConfidenceInterval.unbounded(-15)));
            assertThat(str, equalTo(GenomicRepeatVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(100, 130), "T", "<CNV:TR>", cag)));
            assertThat(str.changeLength(), equalTo(165));
            assertThat(str.minChangeLength(), equalTo(120));
            assertThat(str.maxChangeLength(), equalTo(CountConfidenceInterval.UNBOUNDED));
        }

        @Test
        void expansionHunter() {
            // chr9 27573526 . C <STR2>,<STR349> . PASS SVTYPE=STR;END=27573544;REF=3;RL=18;RU=GGCCCC;REPID=ALS
            Contig chr9 = converter.parseContig("chr9");
            VcfRepeat repeat = VcfRepeatParser.parseExpansionHunter("<STR349>", info("SVTYPE=STR;END=27573544;REF=3;RL=18;RU=GGCCCC;REPID=ALS"), "2/349", "2-2/323-376");
            GenomicRepeatVariant variant = converter.convertRepeat(chr9, "", 27573526, repeat.end(), "C", "<STR349>", repeat.repeatAllele());
            assertThat(variant.start(), equalTo(27573527));
            assertThat(variant.end(), equalTo(27573544));
            assertThat(variant.variantType(), equalTo(VariantType.STR));
            // RL=18 is the reference length in bp
            assertThat(variant.referenceLength(), equalTo(18));
            assertThat(variant.changeLength(), equalTo(349 * 6 - 18));
            assertThat(variant.minChangeLength(), equalTo(323 * 6 - 18));
            assertThat(variant.maxChangeLength(), equalTo(376 * 6 - 18));
        }
    }
}
