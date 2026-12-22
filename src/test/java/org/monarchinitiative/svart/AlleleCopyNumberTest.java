package org.monarchinitiative.svart;

import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.equalTo;
import static org.hamcrest.Matchers.sameInstance;
import static org.junit.jupiter.api.Assertions.assertThrows;

class AlleleCopyNumberTest {

    private static final int UNBOUNDED = CountConfidenceInterval.UNBOUNDED;

    private static CountConfidenceInterval confidenceInterval(int lower, String upper) {
        return upper.equals(".") ? CountConfidenceInterval.unbounded(lower) : CountConfidenceInterval.of(lower, Integer.parseInt(upper));
    }

    @Test
    void unknown() {
        AlleleCopyNumber instance = AlleleCopyNumber.unknown();
        assertThat(instance.isKnown(), equalTo(false));
        assertThat(instance.isPrecise(), equalTo(false));
        assertThat(instance.count(), equalTo(AlleleCopyNumber.UNKNOWN_COUNT));
        assertThat(instance.min(), equalTo(0));
        assertThat(instance.max(), equalTo(UNBOUNDED));
        assertThat(instance.change(), equalTo(CopyNumberChange.UNKNOWN));
        assertThat(instance.toString(), equalTo("."));
        assertThat(AlleleCopyNumber.of(AlleleCopyNumber.UNKNOWN_COUNT), sameInstance(instance));
    }

    @ParameterizedTest
    @CsvSource({
            // count, CI lower, CI upper (. = unbounded), min, max, change
            "0,  0,  0,  0, 0,  LOSS",
            "1,  0,  0,  1, 1,  NEUTRAL",
            "2,  0,  0,  2, 2,  GAIN",
            "5,  0,  0,  5, 5,  GAIN",
            // the confidence interval spans more than one direction of change
            "3, -1,  0,  2, 3,  GAIN",
            "2, -1,  0,  1, 2,  UNKNOWN",
            "1, -1,  1,  0, 2,  UNKNOWN",
            "0,  0,  1,  0, 1,  UNKNOWN",
            // at least 2 copies
            "2,  0,  .,  2, " + UNBOUNDED + ", GAIN",
    })
    void change(int count, int lower, String upper, int min, int max, CopyNumberChange change) {
        CountConfidenceInterval confidenceInterval = confidenceInterval(lower, upper);
        AlleleCopyNumber instance = AlleleCopyNumber.of(count, confidenceInterval);
        assertThat(instance.isKnown(), equalTo(true));
        assertThat(instance.isPrecise(), equalTo(confidenceInterval.isPrecise()));
        assertThat(instance.min(), equalTo(min));
        assertThat(instance.max(), equalTo(max));
        assertThat(instance.change(), equalTo(change));
    }

    @ParameterizedTest
    @CsvSource({
            // estimate, count, CI lower, CI upper
            "2.0,   2,  0, 0",
            "2.6,   3, -1, 0",
            "2.4,   2,  0, 1",
            "2.5,   3, -1, 0",
            "0.4,   0,  0, 1",
            "0.0,   0,  0, 0",
            // the VCF 4.5 tandem repeat example, "CN=3,0.9666"
            "0.9666, 1, -1, 0",
    })
    void ofEstimate(double estimate, int count, int lower, int upper) {
        assertThat(AlleleCopyNumber.ofEstimate(estimate), equalTo(AlleleCopyNumber.of(count, CountConfidenceInterval.of(lower, upper))));
    }

    @ParameterizedTest
    @CsvSource({
            // estimate, lower offset, upper offset (. = unbounded), count, CI lower, CI upper (. = unbounded)
            "3,    -1,    1,  3, -1, 1",
            "3,    -1,    .,  3, -1, .",
            // rounded outwards, so the interval is never narrower than the one given: 1.6 to 3.6 copies
            "2.6,  -1,    1,  3, -2, 1",
            "2.0,  -0.5,  0.5, 2, -1, 1",
            // the lowest copy number is 0
            "1,    -3,    0,  1, -1, 0",
    })
    void ofEstimateWithOffsets(double estimate, double lowerOffset, String upperOffset, int count, int lower, String upper) {
        double upperValue = upperOffset.equals(".") ? Double.POSITIVE_INFINITY : Double.parseDouble(upperOffset);
        assertThat(AlleleCopyNumber.ofEstimate(estimate, lowerOffset, upperValue), equalTo(AlleleCopyNumber.of(count, confidenceInterval(lower, upper))));
    }

    @Test
    void toStringShowsConfidenceInterval() {
        assertThat(AlleleCopyNumber.of(2).toString(), equalTo("2"));
        assertThat(AlleleCopyNumber.of(3, CountConfidenceInterval.of(-1, 0)).toString(), equalTo("3(-1, +0)"));
    }

    @Nested
    class Validation {

        @Test
        void rejectsNegativeCount() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> AlleleCopyNumber.of(-2));
            assertThat(exception.getMessage(), equalTo("Illegal copy number -2. Must be zero or greater, or UNKNOWN_COUNT"));
        }

        @Test
        void rejectsConfidenceIntervalForUnknownCount() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> AlleleCopyNumber.of(AlleleCopyNumber.UNKNOWN_COUNT, CountConfidenceInterval.of(-1, 1)));
            assertThat(exception.getMessage(), equalTo("Illegal copy number confidence interval (-1, +1) for an unknown copy number"));
        }

        @Test
        void rejectsConfidenceIntervalBelowZeroCopies() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> AlleleCopyNumber.of(1, CountConfidenceInterval.of(-2, 0)));
            assertThat(exception.getMessage(), equalTo("Illegal copy number confidence interval (-2, +0) for copy number 1. The lowest copy number must be zero or greater"));
        }

        @ParameterizedTest
        @ValueSource(doubles = {-1, Double.NaN, Double.POSITIVE_INFINITY, 1e10})
        void rejectsIllegalEstimate(double estimate) {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> AlleleCopyNumber.ofEstimate(estimate));
            assertThat(exception.getMessage(), equalTo("Illegal copy number estimate " + estimate + ". Must be zero or greater"));
        }

        @Test
        void rejectsOffsetsWhichDoNotSpanZero() {
            Exception exception = assertThrows(IllegalArgumentException.class, () -> AlleleCopyNumber.ofEstimate(3, 1, 2));
            assertThat(exception.getMessage(), equalTo("Illegal copy number confidence interval (1.0, 2.0). Must span 0"));
        }
    }
}
