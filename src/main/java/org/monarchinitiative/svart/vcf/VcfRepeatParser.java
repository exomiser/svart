package org.monarchinitiative.svart.vcf;

import org.monarchinitiative.svart.CountConfidenceInterval;
import org.monarchinitiative.svart.VariantType;
import org.monarchinitiative.svart.sequence.RepeatAllele;
import org.monarchinitiative.svart.sequence.RepeatSequence;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;
import java.util.function.Function;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static org.monarchinitiative.svart.vcf.VcfInfo.*;

/**
 * Utility class for reading the {@link RepeatSequence} of a tandem repeat allele from the fields of a VCF record.
 * How these are written depends on the version of VCF and the variant caller, so there is a method for each of the
 * supported formats:
 * <ul>
 *     <li>{@link #parseCnvTr} for the {@literal <CNV:TR>} allele of the VCF 4.4 and 4.5 specifications, which
 *     describe the repeat using the RN, RUS, RUL, RUC, RB, CIRUC and CIRB INFO fields.</li>
 *     <li>{@link #parseExpansionHunter} for the {@literal <STRn>} allele written by ExpansionHunter, and so also by
 *     the DRAGEN repeat expansion caller, which describe the repeat using the allele itself and the RU INFO field.</li>
 * </ul>
 * The {@link #parse} method will choose between these based on the ALT allele.
 * <p>
 * A record with more than one sample is read in the same way as one with a single sample, as the alleles of a record
 * are described by its ALT and INFO columns and these are shared by all the samples. The methods here read one ALT
 * allele at a time, so the caller provides all the ALT alleles of the record and the index of the one to read. The
 * only values read from a sample are the optional confidence intervals written by ExpansionHunter, see
 * {@link #parseExpansionHunter(String, Function, List, List)}.
 * <p>
 * Note that a multi-allelic {@literal <CNV:TR>} record must be read as it was written. Tools which split a record into
 * one for each ALT allele cannot split the RUS, RUL, RUC, RB, CIRUC and CIRB fields, as the number of values for each
 * allele is given by the RN field. These records will throw an {@link IllegalArgumentException} as the number of
 * values no longer matches the RN.
 * <p>
 * The result is a {@link VcfRepeat} containing the values needed for
 * {@link VcfConverter#convertRepeat(org.monarchinitiative.svart.Contig, String, int, int, String, String, List)}:
 * <pre>
 * // chr1 100 . T {@literal <CNV:TR>} . . SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,.
 * Map{@literal <String, List<String>>} info = VcfConverter.parseInfo("SVLEN=30;CN=6.5;RUS=CAG;RUC=65;CIRUC=-15,.");
 * VcfRepeat repeat = VcfRepeatParser.parse(100, List.of("{@literal <CNV:TR>}"), 0, info::get);
 * GenomicRepeatVariant variant = vcfConverter.convertRepeat(chr1, "", 100, repeat.end(), "T", "{@literal <CNV:TR>}", repeat.repeatAllele());
 * </pre>
 * The INFO fields are provided by a function returning the values of the field for a key, so that this class has no
 * dependency on a VCF parsing library. With the HTSJDK this is
 * {@code key -> variantContext.getCommonInfo().getAttributeAsStringList(key, ".")}. For an unparsed INFO column use
 * {@link VcfConverter#parseInfo(String)}. A field which is not present may be returned as either null or an empty list.
 *
 * @since 2.0.0
 */
public final class VcfRepeatParser {

    private static final Pattern EXPANSION_HUNTER_ALT = Pattern.compile("<STR(\\d+)>");
    private static final Pattern GENOTYPE_SEPARATOR = Pattern.compile("[/|]");

    private VcfRepeatParser() {
        // static utility class
    }

    /**
     * The repeat allele read from a VCF record.
     *
     * @param end             the end position of the repeat tract in the reference, for use as the {@code end}
     *                        argument of {@link VcfConverter#convertRepeat}
     * @param repeatAllele the repeat sequences, in order, describing the alt allele
     */
    public record VcfRepeat(int end, RepeatAllele repeatAllele) {

        public VcfRepeat {
            Objects.requireNonNull(repeatAllele, "repeatAllele must not be null");
        }
    }

    /**
     * Reads the repeat sequences of a tandem repeat alt allele, choosing the format from the allele: {@literal <CNV:TR>}
     * is read using {@link #parseCnvTr} and {@literal <STRn>} using {@link #parseExpansionHunter(String, Function)}.
     *
     * @param pos      the POS of the VCF record
     * @param alts     all the ALT alleles of the VCF record, in order
     * @param altIndex the zero-based index of the ALT allele to read
     * @param info     a function returning the values of an INFO field of the record
     * @return the end of the reference repeat tract and the repeat sequences of the alt allele
     * @throws IllegalArgumentException if the alt allele is not a supported tandem repeat allele, or the INFO fields
     *                                  do not describe it
     */
    public static VcfRepeat parse(int pos, List<String> alts, int altIndex, Function<String, List<String>> info) {
        String alt = alts.get(altIndex);
        if (isCnvTr(alt)) {
            return parseCnvTr(pos, alts, altIndex, info);
        }
        if (EXPANSION_HUNTER_ALT.matcher(alt).matches()) {
            return parseExpansionHunter(alt, info);
        }
        throw new IllegalArgumentException("Unsupported tandem repeat alt allele '" + alt + "'. Expected <CNV:TR> or <STRn>");
    }

    /**
     * Reads the repeat sequences of a {@literal <CNV:TR>} alt allele as described in the tandem repeats section of the
     * VCF 4.4 and 4.5 specifications. These define the repeat fields identically, the only difference being that
     * version 4.5 deprecates END in favour of SVLEN. For example:
     * <pre>
     * #CHROM POS ID REF ALT                QUAL FILTER INFO
     * chr1   100 .  T   {@literal <CNV:TR>,<CNV:TR>}  .    .      SVLEN=30,30;CN=3,0.9666;RUS=CAG,CAG,CA,CAG;RN=1,3;RB=90,15,2,12
     * </pre>
     * describes the alleles (CAG)30 and (CAG)5(CA)1(CAG)4. The fields are read as follows:
     * <ul>
     *     <li>The end of the reference repeat tract is POS + SVLEN, as the SVLEN of a {@literal <CNV:TR>} allele is
     *     the length of the repeat tract in the reference. END is used if there is no SVLEN. Note that the
     *     specification states that the SVLEN of a repeat which is not present in the reference should be 1, which
     *     cannot be told apart from a repeat tract of one base. If it is known that the repeat is not in the reference
     *     the POS should be used as the end.</li>
     *     <li>RN is the number of repeat sequences for each alt allele. If missing, this is 1 for each
     *     {@literal <CNV:TR>} allele and 0 for any other.</li>
     *     <li>The unit of each repeat sequence is the RUS, or the RUL where there is no RUS.</li>
     *     <li>The unit count is the RUC or, where this is missing, the RB divided by the unit length. A
     *     {@link RepeatSequence} has a whole number of units, so these are rounded to the nearest unit.</li>
     *     <li>The confidence interval of the unit count is the CIRUC or, where this is missing, the CIRB divided by
     *     the unit length. These are rounded outwards to a whole unit, so that the interval is never narrower than
     *     the one in the record. A missing lower bound is 0 and a missing upper bound is unbounded. Where both are
     *     missing there is no confidence interval.</li>
     *     <li>RUB, the number of bases in each individual repeat unit, is not read.</li>
     * </ul>
     *
     * @param pos      the POS of the VCF record
     * @param alts     all the ALT alleles of the VCF record, in order
     * @param altIndex the zero-based index of the ALT allele to read
     * @param info     a function returning the values of an INFO field of the record
     * @return the end of the reference repeat tract and the repeat sequences of the alt allele
     * @throws IllegalArgumentException if the alt allele is not a {@literal <CNV:TR>}, or the INFO fields do not
     *                                  describe it
     */
    public static VcfRepeat parseCnvTr(int pos, List<String> alts, int altIndex, Function<String, List<String>> info) {
        Objects.requireNonNull(info, "info must not be null");
        String alt = alts.get(altIndex);
        if (!isCnvTr(alt)) {
            throw new IllegalArgumentException("Illegal alt allele '" + alt + "'. Expected <CNV:TR>");
        }
        int[] repeatNumbers = repeatNumbers(alts, field(info, "RN"));
        int repeatNumber = repeatNumbers[altIndex];
        if (repeatNumber == 0) {
            throw new IllegalArgumentException("RN of 0 for alt allele " + altIndex + ". A <CNV:TR> allele requires at least one repeat sequence");
        }
        // The repeat sequences of all the alt alleles are written as one list, so those of this allele follow those of
        // the alleles before it.
        int first = Arrays.stream(repeatNumbers, 0, altIndex).sum();
        CnvTrFields fields = CnvTrFields.read(info, Arrays.stream(repeatNumbers).sum());
        List<RepeatSequence> repeatSequences = new ArrayList<>(repeatNumber);
        for (int i = first; i < first + repeatNumber; i++) {
            repeatSequences.add(fields.repeatSequence(i));
        }
        return new VcfRepeat(cnvTrEnd(pos, alts, altIndex, info), RepeatAllele.of(repeatSequences));
    }

    // The INFO fields describing the repeat sequences of a record. Each of these is either missing or has a value for
    // every repeat sequence of the record, with the confidence intervals having two.
    private record CnvTrFields(List<String> rus, List<String> rul, List<String> ruc, List<String> rb, List<String> ciruc, List<String> cirb) {

        static CnvTrFields read(Function<String, List<String>> info, int total) {
            return new CnvTrFields(field(info, "RUS", total), field(info, "RUL", total), field(info, "RUC", total), field(info, "RB", total), field(info, "CIRUC", 2 * total), field(info, "CIRB", 2 * total));
        }

        RepeatSequence repeatSequence(int i) {
            String unitSequence = value(rus, i);
            int unitLength = unitLength(i, unitSequence);
            // the number of units is given by the RUC, or by the RB as a number of bases
            double unitCount;
            CountConfidenceInterval confidenceInterval;
            if (value(ruc, i) != null) {
                unitCount = parseDouble("RUC", value(ruc, i));
                confidenceInterval = confidenceInterval(unitCount, "CIRUC", value(ciruc, 2 * i), value(ciruc, 2 * i + 1), 1);
            } else if (value(rb, i) != null) {
                unitCount = parseInt("RB", value(rb, i)) / (double) unitLength;
                confidenceInterval = confidenceInterval(unitCount, "CIRB", value(cirb, 2 * i), value(cirb, 2 * i + 1), unitLength);
            } else {
                throw new IllegalArgumentException("RUC or RB must be specified for each <CNV:TR> repeat sequence in order to determine the repeat unit count");
            }
            int count = roundToUnit(unitCount);
            return unitSequence == null ? RepeatSequence.ofUnitLength(unitLength, count, confidenceInterval) : RepeatSequence.of(unitSequence, count, confidenceInterval);
        }

        // the length of the RUS, or the RUL where there is no RUS
        private int unitLength(int i, String unitSequence) {
            String value = value(rul, i);
            if (value == null) {
                if (unitSequence == null) {
                    throw new IllegalArgumentException("RUS or RUL must be specified for each <CNV:TR> repeat sequence");
                }
                return unitSequence.length();
            }
            int unitLength = parseInt("RUL", value);
            if (unitLength < 1) {
                throw new IllegalArgumentException("Illegal RUL " + value + ". A repeat unit must have at least one base");
            }
            if (unitSequence != null && unitSequence.length() != unitLength) {
                throw new IllegalArgumentException("RUL " + value + " does not match the length of RUS " + unitSequence);
            }
            return unitLength;
        }
    }

    private static boolean isCnvTr(String alt) {
        return VariantType.isLargeSymbolic(alt) && VariantType.parseType(alt) == VariantType.CNV_TR;
    }

    // "If this field is missing, the RN for each <CNV:TR> allele is assumed to be 1 and 0 otherwise."
    private static int[] repeatNumbers(List<String> alts, List<String> rn) {
        int[] repeatNumbers = new int[alts.size()];
        if (rn.isEmpty()) {
            for (int i = 0; i < repeatNumbers.length; i++) {
                repeatNumbers[i] = isCnvTr(alts.get(i)) ? 1 : 0;
            }
            return repeatNumbers;
        }
        requireSize("RN", rn, alts.size());
        for (int i = 0; i < repeatNumbers.length; i++) {
            // "the missing value '.' should be treated as 0"
            String value = value(rn, i);
            repeatNumbers[i] = value == null ? 0 : parseInt("RN", value);
            if (repeatNumbers[i] < 0) {
                throw new IllegalArgumentException("Illegal RN value '" + value + "'");
            }
        }
        return repeatNumbers;
    }

    private static int cnvTrEnd(int pos, List<String> alts, int altIndex, Function<String, List<String>> info) {
        // SVLEN has one value for each alt allele, although before VCF 4.4 this was a single value
        String svlenValue = alleleValue(info, "SVLEN", alts.size(), altIndex);
        if (svlenValue != null) {
            int referenceLength = parseInt("SVLEN", svlenValue);
            if (referenceLength < 0) {
                throw new IllegalArgumentException("Illegal SVLEN " + svlenValue + ". The SVLEN of a <CNV:TR> allele is the length of the repeat tract in the reference");
            }
            return pos + referenceLength;
        }
        String endValue = value(field(info, "END"), 0);
        if (endValue != null) {
            return parseInt("END", endValue);
        }
        throw new IllegalArgumentException("SVLEN or END must be specified for a <CNV:TR> allele");
    }

    // The confidence interval of a unit count from the bounds of a CIRUC, or those of a CIRB which are in bases. A
    // missing lower bound is 0 and a missing upper bound is unbounded. Where both are missing there is no interval.
    private static CountConfidenceInterval confidenceInterval(double unitCount, String key, String lowerBound, String upperBound, int basesPerUnit) {
        if (lowerBound == null && upperBound == null) {
            return CountConfidenceInterval.precise();
        }
        int count = roundToUnit(unitCount);
        // round outwards so the interval is never narrower than the one in the record
        int min = lowerBound == null ? count : Math.min(count, (int) Math.floor(unitCount + parseDouble(key, lowerBound) / basesPerUnit));
        int lower = Math.max(0, min) - count;
        if (upperBound == null) {
            return CountConfidenceInterval.unbounded(lower);
        }
        int max = Math.max(count, (int) Math.ceil(unitCount + parseDouble(key, upperBound) / basesPerUnit));
        return CountConfidenceInterval.of(lower, max - count);
    }

    // A RepeatSequence has a whole number of units
    private static int roundToUnit(double unitCount) {
        return Math.toIntExact(Math.round(unitCount));
    }

    /**
     * Reads the repeat sequence of a {@literal <STRn>} alt allele as written by ExpansionHunter, where n is the number
     * of repeat units spanned by the allele. This format is also written by the DRAGEN repeat expansion caller, which
     * is based on ExpansionHunter. For example:
     * <pre>
     * #CHROM POS      ID REF ALT              QUAL FILTER INFO
     * chr9   27573526 .  C   {@literal <STR2>,<STR349>}  .    PASS   SVTYPE=STR;END=27573544;REF=3;RL=18;RU=GGCCCC;REPID=ALS
     * </pre>
     * describes the alleles (GGCCCC)2 and (GGCCCC)349. The repeat unit is the RU INFO field and the end of the
     * reference repeat tract is the END INFO field.
     * <p>
     * The repeat sequence will be precise. The confidence interval of the unit count is a genotype field of a sample,
     * use {@link #parseExpansionHunter(String, Function, String, String)} to include this.
     *
     * @param alt  the ALT allele to read
     * @param info a function returning the values of an INFO field of the record
     * @return the end of the reference repeat tract and the repeat sequence of the alt allele
     * @throws IllegalArgumentException if the alt allele is not a {@literal <STRn>}, or the INFO fields do not describe it
     */
    public static VcfRepeat parseExpansionHunter(String alt, Function<String, List<String>> info) {
        return parseExpansionHunter(alt, info, List.of(), List.of());
    }

    /**
     * Reads the repeat sequence of a {@literal <STRn>} alt allele as written by ExpansionHunter, including the
     * confidence interval of the unit count for a sample. See {@link #parseExpansionHunter(String, Function)} for
     * details of the INFO fields.
     * <p>
     * The confidence interval is found in the genotype fields of a sample. These are named REPCN and REPCI in current
     * versions of ExpansionHunter and DRAGEN, and CN and CI in older versions. They contain a value for each allele of
     * the genotype:
     * <pre>
     * FORMAT                               sample
     * GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR     1/2:SPANNING/INREPEAT:2/349:2-2/323-376:19/0:3/6:0/459
     * </pre>
     * Here the {@literal <STR349>} allele has a confidence interval of 323 to 376 repeat units. Where the sample does
     * not have the alt allele, or the values are missing, the repeat sequence will be precise.
     * <p>
     * These fields describe a single sample. For a record with more than one sample provide the fields of the sample
     * of interest, or use {@link #parseExpansionHunter(String, Function, List, List)} to provide those of several.
     *
     * @param alt   the ALT allele to read
     * @param info  a function returning the values of an INFO field of the record
     * @param repcn the REPCN (or CN) genotype field of the sample, e.g. 2/349
     * @param repci the REPCI (or CI) genotype field of the sample, e.g. 2-2/323-376
     * @return the end of the reference repeat tract and the repeat sequence of the alt allele
     * @throws IllegalArgumentException if the alt allele is not a {@literal <STRn>}, or the fields do not describe it
     */
    public static VcfRepeat parseExpansionHunter(String alt, Function<String, List<String>> info, String repcn, String repci) {
        Objects.requireNonNull(repcn, "repcn must not be null");
        Objects.requireNonNull(repci, "repci must not be null");
        return parseExpansionHunter(alt, info, List.of(repcn), List.of(repci));
    }

    /**
     * Reads the repeat sequence of a {@literal <STRn>} alt allele as written by ExpansionHunter, including the
     * confidence interval of the unit count from the samples of a multi-sample record. See
     * {@link #parseExpansionHunter(String, Function, String, String)} for details of the fields.
     * <p>
     * A {@literal <STRn>} allele is named for the most likely unit count, so the same allele can have a different
     * confidence interval in each sample which has it:
     * <pre>
     * FORMAT          proband                mother                 father
     * GT:REPCN:REPCI  1/2:2/349:2-2/323-376  0/2:3/349:3-3/310-360  0/1:3/2:3-3/2-2
     * </pre>
     * As a variant describes the allele and not a sample, the confidence interval used is the one which contains those
     * of all the samples provided, here 310 to 376 repeat units for the {@literal <STR349>} allele. Samples which do
     * not have the alt allele, or have missing values, are ignored.
     *
     * @param alt   the ALT allele to read
     * @param info  a function returning the values of an INFO field of the record
     * @param repcn the REPCN (or CN) genotype field of each sample
     * @param repci the REPCI (or CI) genotype field of each sample, in the same order as the repcn
     * @return the end of the reference repeat tract and the repeat sequence of the alt allele
     * @throws IllegalArgumentException if the alt allele is not a {@literal <STRn>}, or the fields do not describe it
     */
    public static VcfRepeat parseExpansionHunter(String alt, Function<String, List<String>> info, List<String> repcn, List<String> repci) {
        Objects.requireNonNull(info, "info must not be null");
        Objects.requireNonNull(repcn, "repcn must not be null");
        Objects.requireNonNull(repci, "repci must not be null");
        if (repcn.size() != repci.size()) {
            throw new IllegalArgumentException("REPCN and REPCI must be provided for the same number of samples but found " + repcn.size() + " and " + repci.size());
        }
        Matcher matcher = EXPANSION_HUNTER_ALT.matcher(alt);
        if (!matcher.matches()) {
            throw new IllegalArgumentException("Illegal alt allele '" + alt + "'. Expected <STRn> where n is the number of repeat units");
        }
        int count = parseInt("ALT", matcher.group(1));
        String unitSequence = value(field(info, "RU"), 0);
        if (unitSequence == null) {
            throw new IllegalArgumentException("RU must be specified for a <STRn> allele");
        }
        String endValue = value(field(info, "END"), 0);
        if (endValue == null) {
            throw new IllegalArgumentException("END must be specified for a <STRn> allele");
        }
        CountConfidenceInterval confidenceInterval = expansionHunterConfidenceInterval(count, repcn, repci);
        return new VcfRepeat(parseInt("END", endValue), RepeatAllele.of(RepeatSequence.of(unitSequence, count, confidenceInterval)));
    }

    // The allele can be found more than once, in a homozygous genotype or in several samples. The interval returned
    // is the one containing all of these.
    private static CountConfidenceInterval expansionHunterConfidenceInterval(int count, List<String> repcns, List<String> repcis) {
        int min = count;
        int max = count;
        for (int sample = 0; sample < repcns.size(); sample++) {
            String repcn = Objects.requireNonNull(repcns.get(sample), "repcn must not be null").strip();
            String repci = Objects.requireNonNull(repcis.get(sample), "repci must not be null").strip();
            if (repcn.isEmpty() || repcn.equals(MISSING) || repci.isEmpty() || repci.equals(MISSING)) {
                continue;
            }
            String[] counts = GENOTYPE_SEPARATOR.split(repcn);
            String[] intervals = GENOTYPE_SEPARATOR.split(repci);
            if (counts.length != intervals.length) {
                throw new IllegalArgumentException("REPCN '" + repcn + "' and REPCI '" + repci + "' must have the same number of alleles");
            }
            for (int i = 0; i < counts.length; i++) {
                if (counts[i].equals(MISSING) || intervals[i].equals(MISSING) || parseInt("REPCN", counts[i]) != count) {
                    continue;
                }
                String[] bounds = intervals[i].split("-");
                if (bounds.length != 2) {
                    throw new IllegalArgumentException("Illegal REPCI value '" + intervals[i] + "'. Expected the lowest and highest counts e.g. 323-376");
                }
                min = Math.min(min, parseInt("REPCI", bounds[0]));
                max = Math.max(max, parseInt("REPCI", bounds[1]));
            }
        }
        return CountConfidenceInterval.of(Math.max(0, min) - count, max - count);
    }
}
