package org.monarchinitiative.svart.vcf;

import org.monarchinitiative.svart.ConfidenceInterval;

import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.function.Function;

/**
 * Reads the values of the INFO fields of a VCF record, provided by a function returning the values of a field for a
 * key. A field which is not present may be returned as either null or an empty list, and the missing value '.' is
 * treated as absent.
 * <p>
 * Several fields were changed by VCF 4.4 from having a single value, or pair of values, for the record to having one
 * for each ALT allele, e.g. SVLEN, CIPOS, CIEND, MATEID and EVENT. These are determined by the number
 * of values, so that the VCF version is not needed.
 */
final class VcfInfo {

    static final String MISSING = ".";

    private VcfInfo() {
        // static utility class
    }

    /**
     * The lower and upper bound of a confidence interval, either of which may be null when missing.
     */
    record Bounds(String lower, String upper) {

        static final Bounds MISSING_BOUNDS = new Bounds(null, null);

        boolean isMissing() {
            return lower == null && upper == null;
        }
    }

    static Map<String, List<String>> parseInfo(String info) {
        Objects.requireNonNull(info, "info must not be null");
        Map<String, List<String>> fields = new LinkedHashMap<>();
        if (info.isEmpty() || info.equals(MISSING)) {
            return fields;
        }
        for (String field : info.split(";")) {
            if (field.isEmpty()) {
                continue;
            }
            int equals = field.indexOf('=');
            if (equals < 0) {
                fields.put(field, List.of());
            } else {
                fields.put(field.substring(0, equals), List.of(field.substring(equals + 1).split(",", -1)));
            }
        }
        return fields;
    }

    // The values of a field, or an empty list if the field is missing or only contains the missing value.
    static List<String> field(Function<String, List<String>> info, String key) {
        List<String> values = info.apply(key);
        if (values == null || values.isEmpty() || (values.size() == 1 && isMissing(values.get(0)))) {
            return List.of();
        }
        return values;
    }

    static List<String> field(Function<String, List<String>> info, String key, int expectedSize) {
        List<String> values = field(info, key);
        if (!values.isEmpty()) {
            requireSize(key, values, expectedSize);
        }
        return values;
    }

    /**
     * The value of a field for an ALT allele, where the field has either one value for each ALT allele (from VCF 4.4)
     * or a single value for the record (before VCF 4.4).
     *
     * @return the value, or null if this is missing
     */
    static String alleleValue(Function<String, List<String>> info, String key, int altCount, int altIndex) {
        List<String> values = field(info, key);
        if (values.isEmpty()) {
            return null;
        }
        if (values.size() == altCount) {
            return value(values, altIndex);
        }
        if (values.size() == 1) {
            return value(values, 0);
        }
        throw new IllegalArgumentException("Expected 1 or " + altCount + " values for " + key + " but found " + values.size() + " " + values);
    }

    /**
     * The bounds of a confidence interval for an ALT allele, where the field has either a pair of values for each ALT
     * allele (from VCF 4.4) or a single pair for the record (before VCF 4.4).
     */
    static Bounds alleleBounds(Function<String, List<String>> info, String key, int altCount, int altIndex) {
        List<String> values = field(info, key);
        if (values.isEmpty()) {
            return Bounds.MISSING_BOUNDS;
        }
        if (values.size() == 2 * altCount) {
            return new Bounds(value(values, 2 * altIndex), value(values, 2 * altIndex + 1));
        }
        if (values.size() == 2) {
            return new Bounds(value(values, 0), value(values, 1));
        }
        throw new IllegalArgumentException("Expected 2 or " + 2 * altCount + " values for " + key + " but found " + values.size() + " " + values);
    }

    /**
     * A positional confidence interval, such as CIPOS, for an ALT allele. A missing bound is 0.
     */
    static ConfidenceInterval confidenceInterval(Function<String, List<String>> info, String key, int altCount, int altIndex) {
        return confidenceInterval(key, alleleBounds(info, key, altCount, altIndex));
    }

    /**
     * A positional confidence interval from the bounds of a field. A missing bound is 0.
     */
    static ConfidenceInterval confidenceInterval(String key, Bounds bounds) {
        if (bounds.isMissing()) {
            return ConfidenceInterval.precise();
        }
        int lower = bounds.lower() == null ? 0 : parseInt(key, bounds.lower());
        int upper = bounds.upper() == null ? 0 : parseInt(key, bounds.upper());
        return ConfidenceInterval.of(lower, upper);
    }

    static void requireSize(String key, List<String> values, int expectedSize) {
        if (values.size() != expectedSize) {
            throw new IllegalArgumentException("Expected " + expectedSize + " values for " + key + " but found " + values.size() + " " + values);
        }
    }

    // The value at the index, or null if the field or the value is missing.
    static String value(List<String> values, int index) {
        if (index >= values.size()) {
            return null;
        }
        String value = values.get(index);
        return isMissing(value) ? null : value.strip();
    }

    static boolean isMissing(String value) {
        return value == null || value.isBlank() || value.strip().equals(MISSING);
    }

    static int parseInt(String key, String value) {
        try {
            return Integer.parseInt(value);
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException("Illegal " + key + " value '" + value + "'. Expected an integer", e);
        }
    }

    static double parseDouble(String key, String value) {
        try {
            return Double.parseDouble(value);
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException("Illegal " + key + " value '" + value + "'. Expected a number", e);
        }
    }
}
