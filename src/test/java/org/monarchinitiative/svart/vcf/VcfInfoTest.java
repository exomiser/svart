package org.monarchinitiative.svart.vcf;

import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import org.monarchinitiative.svart.ConfidenceInterval;
import org.monarchinitiative.svart.vcf.VcfInfo.Bounds;

import java.util.List;
import java.util.Map;
import java.util.function.Function;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.*;
import static org.junit.jupiter.api.Assertions.assertThrows;

class VcfInfoTest {

    private static Function<String, List<String>> info(String info) {
        return VcfInfo.parseInfo(info)::get;
    }

    @Nested
    class ParseInfo {

        @Test
        void splitsFieldsAndValues() {
            Map<String, List<String>> info = VcfInfo.parseInfo("SVLEN=30,30;CN=3,0.9666;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12");
            assertThat(info.keySet(), contains("SVLEN", "CN", "RUS", "RN", "RB"));
            assertThat(info.get("SVLEN"), equalTo(List.of("30", "30")));
            assertThat(info.get("RUS"), equalTo(List.of("CAG", "CAG", "CA", "CAG")));
            assertThat(info.get("RUC"), nullValue());
        }

        @Test
        void flagHasNoValues() {
            Map<String, List<String>> info = VcfInfo.parseInfo("IMPRECISE;SVTYPE=STR");
            assertThat(info.get("IMPRECISE"), equalTo(List.of()));
            assertThat(info.get("SVTYPE"), equalTo(List.of("STR")));
        }

        @Test
        void keepsEmptyValues() {
            // VCF 4.5 - "The empty string should be used to encode missing values in lists of strings."
            Map<String, List<String>> info = VcfInfo.parseInfo("MATEID=bnd_V,;EVENT=,tra1");
            assertThat(info.get("MATEID"), equalTo(List.of("bnd_V", "")));
            assertThat(info.get("EVENT"), equalTo(List.of("", "tra1")));
        }

        @ParameterizedTest
        @ValueSource(strings = {"", "."})
        void emptyInfo(String info) {
            assertThat(VcfInfo.parseInfo(info).isEmpty(), equalTo(true));
        }

        @Test
        void vcfConverterParseInfoIsTheSame() {
            String info = "SVLEN=30,30;CN=1,2;IMPRECISE";
            assertThat(VcfConverter.parseInfo(info), equalTo(VcfInfo.parseInfo(info)));
        }
    }

    @Nested
    class Field {

        @ParameterizedTest
        @CsvSource(delimiter = '|', value = {
                // a field which is not present, or only contains the missing value, is absent
                "SVTYPE=DEL",
                "SVLEN=.",
                "SVLEN=",
        })
        void missingFieldIsEmpty(String info) {
            assertThat(VcfInfo.field(info(info), "SVLEN"), equalTo(List.of()));
        }

        @Test
        void nullFromFunctionIsEmpty() {
            assertThat(VcfInfo.field(key -> null, "SVLEN"), equalTo(List.of()));
        }

        @Test
        void missingValueInListIsNull() {
            List<String> values = VcfInfo.field(info("SVLEN=30,.,20"), "SVLEN");
            assertThat(VcfInfo.value(values, 0), equalTo("30"));
            assertThat(VcfInfo.value(values, 1), nullValue());
            assertThat(VcfInfo.value(values, 3), nullValue());
        }
    }

    @Nested
    class AlleleValue {

        @ParameterizedTest
        @CsvSource(delimiter = '|', value = {
                // info | altCount | altIndex | expected (empty for null)
                // VCF 4.4 - a value for each alt allele
                "SVLEN=10,20  | 2 | 0 | 10",
                "SVLEN=10,20  | 2 | 1 | 20",
                "SVLEN=10,.   | 2 | 1 | ",
                // before VCF 4.4 - a single value for the record
                "SVLEN=-10    | 2 | 1 | -10",
                "SVLEN=10     | 1 | 0 | 10",
                "SVTYPE=DEL   | 1 | 0 | ",
        })
        void alleleValue(String info, int altCount, int altIndex, String expected) {
            assertThat(VcfInfo.alleleValue(info(info), "SVLEN", altCount, altIndex), equalTo(expected));
        }

        @Test
        void throwsWithWrongNumberOfValues() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> VcfInfo.alleleValue(info("SVLEN=10,20"), "SVLEN", 3, 0));
            assertThat(exception.getMessage(), equalTo("Expected 1 or 3 values for SVLEN but found 2 [10, 20]"));
        }
    }

    @Nested
    class AlleleBounds {

        @ParameterizedTest
        @CsvSource(delimiter = '|', value = {
                // info | altCount | altIndex | lower | upper (empty for null)
                // VCF 4.4 - a pair for each alt allele
                "CIPOS=-1,1,-5,5 | 2 | 0 | -1 | 1",
                "CIPOS=-1,1,-5,5 | 2 | 1 | -5 | 5",
                "CIPOS=-1,1,-5,. | 2 | 1 | -5 | ",
                // before VCF 4.4 - a single pair for the record
                "CIPOS=-56,20    | 2 | 1 | -56 | 20",
                "CIPOS=-56,20    | 1 | 0 | -56 | 20",
        })
        void alleleBounds(String info, int altCount, int altIndex, String lower, String upper) {
            assertThat(VcfInfo.alleleBounds(info(info), "CIPOS", altCount, altIndex), equalTo(new Bounds(lower, upper)));
        }

        @Test
        void missingFieldHasMissingBounds() {
            Bounds bounds = VcfInfo.alleleBounds(info("SVLEN=30"), "CIPOS", 1, 0);
            assertThat(bounds.isMissing(), equalTo(true));
        }

        @Test
        void throwsWithWrongNumberOfValues() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> VcfInfo.alleleBounds(info("CIPOS=-1,1,-5"), "CIPOS", 2, 0));
            assertThat(exception.getMessage(), equalTo("Expected 2 or 4 values for CIPOS but found 3 [-1, 1, -5]"));
        }
    }

    @Nested
    class PositionConfidenceInterval {

        @ParameterizedTest
        @CsvSource(delimiter = '|', value = {
                "CIPOS=-56,20 | -56 | 20",
                // a missing bound is 0
                "CIPOS=.,20   |   0 | 20",
                "SVLEN=30     |   0 |  0",
        })
        void confidenceInterval(String info, int lower, int upper) {
            assertThat(VcfInfo.confidenceInterval(info(info), "CIPOS", 1, 0), equalTo(ConfidenceInterval.of(lower, upper)));
        }

        @Test
        void throwsWithNonInteger() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> VcfInfo.confidenceInterval(info("CIPOS=-5.5,5"), "CIPOS", 1, 0));
            assertThat(exception.getMessage(), equalTo("Illegal CIPOS value '-5.5'. Expected an integer"));
        }
    }
}
