package org.monarchinitiative.svart;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.*;
import static org.junit.jupiter.api.Assertions.assertThrows;

class CountConfidenceIntervalTest {

    @Test
    void precise() {
        CountConfidenceInterval instance = CountConfidenceInterval.precise();
        assertThat(instance.isPrecise(), equalTo(true));
        assertThat(instance.isUnbounded(), equalTo(false));
        assertThat(instance.min(65), equalTo(65));
        assertThat(instance.max(65), equalTo(65));
        assertThat(instance.toString(), equalTo(""));
        assertThat(CountConfidenceInterval.of(0, 0), sameInstance(instance));
    }

    @Test
    void bounded() {
        CountConfidenceInterval instance = CountConfidenceInterval.of(-15, 5);
        assertThat(instance.isPrecise(), equalTo(false));
        assertThat(instance.isUnbounded(), equalTo(false));
        assertThat(instance.min(65), equalTo(50));
        assertThat(instance.max(65), equalTo(70));
        assertThat(instance.toString(), equalTo("(-15, +5)"));
    }

    @Test
    void unbounded() {
        // VCF RUC=65;CIRUC=-15,. - at least 50 repeat units, most likely 65
        CountConfidenceInterval instance = CountConfidenceInterval.unbounded(-15);
        assertThat(instance.isPrecise(), equalTo(false));
        assertThat(instance.isUnbounded(), equalTo(true));
        assertThat(instance.min(65), equalTo(50));
        assertThat(instance.max(65), equalTo(CountConfidenceInterval.UNBOUNDED));
        assertThat(instance.toString(), equalTo("(-15, +.)"));
        assertThat(CountConfidenceInterval.of(-15, CountConfidenceInterval.UNBOUNDED), equalTo(instance));
    }

    @Test
    void unboundedWithAKnownLowestCount() {
        // at least 65 repeat units
        CountConfidenceInterval instance = CountConfidenceInterval.unbounded(0);
        assertThat(instance.isPrecise(), equalTo(false));
        assertThat(instance.min(65), equalTo(65));
        assertThat(instance.max(65), equalTo(CountConfidenceInterval.UNBOUNDED));
    }

    @ParameterizedTest
    @CsvSource({
            "1, 0",
            "0, -1",
            "1, -1",
            "5, 10",
    })
    void illegalBounds(int lowerBound, int upperBound) {
        assertThrows(IllegalArgumentException.class, () -> CountConfidenceInterval.of(lowerBound, upperBound));
    }

    @Test
    void illegalUnboundedLowerBound() {
        assertThrows(IllegalArgumentException.class, () -> CountConfidenceInterval.unbounded(1));
    }
}
