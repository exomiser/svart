package org.monarchinitiative.svart.vcf;

import org.monarchinitiative.svart.*;
import org.monarchinitiative.svart.assembly.GenomicAssembly;
import org.monarchinitiative.svart.ConfidenceInterval;
import org.monarchinitiative.svart.sequence.RepeatAllele;
import org.monarchinitiative.svart.sequence.RepeatSequence;
import org.monarchinitiative.svart.sequence.VariantTrimmer;
import org.monarchinitiative.svart.sequence.VariantTrimmer.VariantPosition;

import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Optional;
import java.util.Set;
import java.util.function.Function;

import static org.monarchinitiative.svart.vcf.VcfInfo.*;

/**
 * Utility class for converting VCF variants into {@link GenomicVariant} objects. This class assumes VCF input coordinates with
 * the positions being provided as FULLY_CLOSED (one-based) on the POSITIVE strand. The class will trim any non-symbolic/breakend
 * alleles.
 * <p>
 * The {@linkplain #convertAllele} methods convert any ALT allele of a VCF record, choosing the kind of
 * {@link GenomicVariant} from the allele and reading the values it needs from the INFO fields. These are the simplest
 * way to convert a VCF record.
 * <p>
 * There is also a method for each kind of {@link GenomicVariant}, for use where the values have already been read:
 * {@link #convert} for sequence alleles,
 * {@linkplain #convertSymbolic} for symbolic alleles such as {@literal <DEL>}, {@linkplain #convertBreakend} for
 * breakend alleles, {@linkplain #convertRepeat} for tandem repeat alleles such as {@literal <CNV:TR>} and
 * {@linkplain #convertCopyNumber} for copy number alleles such as {@literal <CNV>}.
 */
public final class VcfConverter {

    // ALT alleles which do not describe a variant: no ALT allele, an allele missing due to an upstream deletion, and
    // the 'any other allele' of a gVCF reference block
    private static final Set<String> NON_VARIANT_ALLELES = Set.of(".", "*", "<*>", "<NON_REF>");

    private final GenomicAssembly genomicAssembly;
    private final VariantTrimmer variantTrimmer;
    private final VcfBreakendResolver vcfBreakendResolver;

    public VcfConverter(GenomicAssembly genomicAssembly, VariantTrimmer variantTrimmer) {
        this.genomicAssembly = Objects.requireNonNull(genomicAssembly);
        this.variantTrimmer = Objects.requireNonNull(variantTrimmer);
        this.vcfBreakendResolver = new VcfBreakendResolver(genomicAssembly);
    }

    /**
     * @return The {@link GenomicAssembly} being used by the instance of this class.
     */
    public GenomicAssembly genomicAssembly() {
        return genomicAssembly;
    }

    /**
     * @return The {@link VariantTrimmer} being used by the instance of this class.
     */
    public VariantTrimmer variantTrimmer() {
        return variantTrimmer;
    }

    /**
     * This method will attempt to find a matching {@link Contig} for the identifier provided. Note that for ambiguous
     * identifiers such as '1' or 'chr1' it is possible for the incorrect {@link Contig} to be returned. Using unique
     * identifiers specific for an assembly, such as RefSeq or GenBank, will result in the correct {@link Contig} being
     * returned.
     * <p>
     * Identifiers not recognised by the {@link GenomicAssembly} will return an instance of the unknown {@link Contig}.
     * Clients should decide how to handle this in their system by checking for {@code contig.isUnknown()} before passing
     * the contig into any of the {@code convert} methods in this class as this will almost always result in an unrecoverable
     * {@link CoordinatesOutOfBoundsException} being thrown.
     *
     * @param chr the value found in the CHR field of the VCF file
     * @return the {@link Contig} in the {@link GenomicAssembly} for the {@link VcfConverter} instance or Contig.unknown()
     * if not found.
     */
    public Contig parseContig(String chr) {
        return genomicAssembly.contigByName(chr);
    }


    /**
     * Creates a {@link GenomicVariant} from the input VCF values. This method will only accept precise sequence variants,
     * i.e. those with known REF and ALT allele sequences.
     * <p>
     * All input values should be provided exactly as seen in the VCF record, apart from multi allelic sites which should
     * be split by alt allele and input separately. This class will handle the trimming of variants using the {@link VariantTrimmer}
     * provided in the class constructor.
     * <p>
     * For symbolic variants it is necessary to use one of the  {@linkplain #convertSymbolic} methods as those variants
     * require more information to be provided, which cannot be computed due to the input sequence being missing.
     *
     * @throws IllegalArgumentException if provided with a symbolic or multi-alleleic alt allele.
     */
    public GenomicVariant convert(Contig contig, String id, int pos, String ref, String alt) {
        VariantPosition trimmed = checkAndTrimNonSymbolic(pos, ref, alt);
        return GenomicVariant.of(contig, id, Strand.POSITIVE, CoordinateSystem.ONE_BASED, trimmed.start(), trimmed.ref(), trimmed.alt());
    }

    private VariantPosition checkAndTrimNonSymbolic(int pos, String ref, String alt) {
        VariantType.requireNonSymbolic(alt);
        return variantTrimmer.trim(Strand.POSITIVE, pos, ref, alt);
    }

    /**
     * Returns a {@link GenomicVariant} created from the VCF input value arguments for
     * symbolic alleles. This method will accept any type of symbolic alt allele (e.g. {@literal <DEL>}).
     * <p>
     * Alleles will be trimmed according to the {@link VariantTrimmer} supplied to this class.
     * <p>
     * Multi-allelic (e.g. CTT,CCT), breakend (e.g. {@literal C[2:12345[}), tandem repeat (e.g. {@literal <CNV:TR>}
     * or {@literal <STR12>}) or copy number (e.g. {@literal <CNV>} or {@literal <CN0>}) ALT alleles are not supported
     * and will throw an {@link IllegalArgumentException}. Use a {@linkplain #convertBreakend} method for breakend
     * alleles, a {@linkplain #convertRepeat} method for tandem repeat alleles and a {@linkplain #convertCopyNumber}
     * method for copy number alleles. The SVLEN of a tandem repeat allele is the length of the repeat in the reference
     * and that of a copy number allele is the length of the segment, neither of which is the length of the change.
     * <p>
     * Note that the svlen argument is the changeLength of the variant, which is negative for a {@literal <DEL>}. From
     * VCF 4.4 the SVLEN field is always positive, being the number of bases deleted, inserted, duplicated or inverted.
     *
     * @throws IllegalArgumentException when supplied with a multi-allelic, breakend, tandem repeat or copy number alt
     *                                  allele
     */
    public GenomicVariant convertSymbolic(Contig contig, String id, int pos, int end, String ref, String alt, int svlen) {
        if (VariantType.isBreakend(alt)) {
            throw new IllegalArgumentException("Cannot convert breakend to a symbolic variant: '" + contig.name() + "-" + pos + "-" + ref + "-" + alt + "'");
        }
        VariantType.requireSymbolic(alt);
        requireSymbolicKind(contig, pos, ref, alt);
        VariantPosition trimmed = variantTrimmer.trim(Strand.POSITIVE, pos, ref, alt);
        Coordinates coordinates = Coordinates.of(CoordinateSystem.ONE_BASED, trimmed.start(), end);
        return GenomicVariant.of(contig, id, Strand.POSITIVE, coordinates, trimmed.ref(), trimmed.alt(), svlen);
    }

    /**
     * Returns a {@link GenomicVariant} created from the VCF input value arguments for
     * symbolic alleles. This method will accept any type of symbolic alt allele (e.g. {@literal <DEL>}).
     * <p>
     * Alleles will be trimmed according to the {@link VariantTrimmer} supplied to this class.
     * <p>
     * Multi-allelic (e.g. CTT,CCT), breakend (e.g. {@literal C[2:12345[}), tandem repeat (e.g. {@literal <CNV:TR>}
     * or {@literal <STR12>}) or copy number (e.g. {@literal <CNV>} or {@literal <CN0>}) ALT alleles are not supported
     * and will throw an {@link IllegalArgumentException}. Use a {@linkplain #convertBreakend} method for breakend
     * alleles, a {@linkplain #convertRepeat} method for tandem repeat alleles and a {@linkplain #convertCopyNumber}
     * method for copy number alleles. The SVLEN of a tandem repeat allele is the length of the repeat in the reference
     * and that of a copy number allele is the length of the segment, neither of which is the length of the change.
     * <p>
     * Note that the svlen argument is the changeLength of the variant, which is negative for a {@literal <DEL>}. From
     * VCF 4.4 the SVLEN field is always positive, being the number of bases deleted, inserted, duplicated or inverted.
     *
     * @throws IllegalArgumentException when supplied with a multi-allelic, breakend, tandem repeat or copy number alt
     *                                  allele
     */
    public GenomicSymbolicVariant convertSymbolic(Contig contig, String id, int start, ConfidenceInterval startCi, int end, ConfidenceInterval endCi, String ref, String alt, int svlen) {
        if (VariantType.isBreakend(alt)) {
            throw new IllegalArgumentException("Cannot convert breakend to a symbolic variant: '" + contig.name() + "-" + start + "-" + ref + "-" + alt + "'");
        }
        VariantType.requireSymbolic(alt);
        requireSymbolicKind(contig, start, ref, alt);
        VariantPosition trimmed = variantTrimmer.trim(Strand.POSITIVE, start, ref, alt);
        Coordinates coordinates = Coordinates.of(CoordinateSystem.ONE_BASED, trimmed.start(), startCi, end, endCi);
        return GenomicSymbolicVariant.of(contig, id, Strand.POSITIVE, coordinates, trimmed.ref(), trimmed.alt(), svlen);
    }

    // A symbolic variant cannot hold the repeat sequences or the copy number, and the SVLEN of these alleles is not
    // their changeLength.
    private static void requireSymbolicKind(Contig contig, int pos, String ref, String alt) {
        VariantType baseType = VariantType.parseType(alt).baseType();
        if (baseType == VariantType.REPEAT) {
            throw new IllegalArgumentException("Cannot convert repeat allele to a symbolic variant: '" + contig.name() + "-" + pos + "-" + ref + "-" + alt + "'. Use convertRepeat for tandem repeat alleles");
        }
        if (baseType == VariantType.CNV) {
            throw new IllegalArgumentException("Cannot convert copy number allele to a symbolic variant: '" + contig.name() + "-" + pos + "-" + ref + "-" + alt + "'. Use convertCopyNumber for copy number alleles");
        }
    }

    /**
     * Returns a {@link GenomicBreakendVariant} created from the VCF input value arguments.
     * <p>
     * This method will only accept a breakend alt allele (e.g. {@literal C[2:12345[} or {@literal C.}). The values
     * returned by the {@link GenomicBreakendVariant} for the coordinates, ref and alt alleles can be very different
     * to the input VCF values. Use the {@link VcfBreakendFormatter} to convert these back to their VCF representation.
     * <p>
     * As with the other convert methods, the ref base is handled according to the
     * {@link VariantTrimmer.BaseRetentionStrategy} of the {@link VariantTrimmer} of this converter. When
     * {@link VariantTrimmer.BaseRetentionStrategy#RETAINING}, the {@link GenomicBreakendVariant} keeps the VCF ref base
     * and its start and end cover this base. When {@link VariantTrimmer.BaseRetentionStrategy#REMOVING}, the ref is
     * empty and the start and end are those of the left breakend, i.e. the zero-length position of the break. In this
     * case the original ref base cannot be recovered without a reference sequence and the
     * {@link VcfBreakendFormatter} will use an 'N' in its place.
     * <p>
     * The symbolic {@literal <BND>} and {@literal <TRA>} alleles are not accepted by this method. Use a
     * {@linkplain #convertSymbolic} method for these.
     *
     * @throws IllegalArgumentException when supplied with a non-breakend alt allele
     */
    public GenomicBreakendVariant convertBreakend(Contig contig, String id, int position, String ref, String alt, String mateId, String eventId) {
        VariantType.requireBreakend(alt);
        return convertBreakend(contig, id, position, ConfidenceInterval.precise(), ref, alt, ConfidenceInterval.precise(), mateId, eventId);
    }

    /**
     * Returns a {@link GenomicBreakendVariant} created from the VCF input value arguments.
     * <p>
     * This method will only accept a breakend alt allele (e.g. {@literal C[2:12345[} or {@literal C.}). The values
     * returned by the {@link GenomicBreakendVariant} for the coordinates, ref and alt alleles can be very different
     * to the input VCF values. Use the {@link VcfBreakendFormatter} to convert these back to their VCF representation.
     * <p>
     * As with the other convert methods, the ref base is handled according to the
     * {@link VariantTrimmer.BaseRetentionStrategy} of the {@link VariantTrimmer} of this converter. When
     * {@link VariantTrimmer.BaseRetentionStrategy#RETAINING}, the {@link GenomicBreakendVariant} keeps the VCF ref base
     * and its start and end cover this base. When {@link VariantTrimmer.BaseRetentionStrategy#REMOVING}, the ref is
     * empty and the start and end are those of the left breakend, i.e. the zero-length position of the break. In this
     * case the original ref base cannot be recovered without a reference sequence and the
     * {@link VcfBreakendFormatter} will use an 'N' in its place.
     * <p>
     * The symbolic {@literal <BND>} and {@literal <TRA>} alleles are not accepted by this method. Use a
     * {@linkplain #convertSymbolic} method for these.
     *
     * @throws IllegalArgumentException when supplied with a non-breakend alt allele
     */
    public GenomicBreakendVariant convertBreakend(Contig contig, String id, int position, ConfidenceInterval ciPos, String ref, String alt, ConfidenceInterval ciEnd, String mateId, String eventId) {
        VariantType.requireBreakend(alt);
        // the alt allele needs to be resolved with the ref (padding) base present, so the trimming is done afterwards
        GenomicBreakendVariant resolved = vcfBreakendResolver.resolve(eventId, id, mateId, contig, position, ciPos, ciEnd, ref, alt);
        return variantTrimmer.trimVariant(resolved);
    }

    /**
     * Returns a {@link GenomicCopyNumberVariant} created from the VCF input value arguments for a copy number allele,
     * with precise coordinates. See
     * {@link #convertCopyNumber(Contig, String, int, ConfidenceInterval, int, ConfidenceInterval, String, String, AlleleCopyNumber)}
     * for details.
     *
     * @throws IllegalArgumentException when supplied with a multi-allelic alt allele or an alt allele which is not a
     *                                  copy number allele
     * @since 2.0.0
     */
    public GenomicCopyNumberVariant convertCopyNumber(Contig contig, String id, int pos, int end, String ref, String alt, AlleleCopyNumber copyNumber) {
        return convertCopyNumber(contig, id, pos, ConfidenceInterval.precise(), end, ConfidenceInterval.precise(), ref, alt, copyNumber);
    }

    /**
     * Returns a {@link GenomicCopyNumberVariant} created from the VCF input value arguments for a copy number allele,
     * such as {@literal <CNV>}, {@literal <CNV:GAIN>} or {@literal <CN0>}. The ref allele is the padding base at POS,
     * which is handled according to the {@link VariantTrimmer.BaseRetentionStrategy} of the {@link VariantTrimmer} of
     * this converter, as for the {@linkplain #convertSymbolic} methods.
     * <p>
     * For example, the VCF 4.5 specification describes a segment from position 101 to 130 with allele copy numbers of
     * 1 and 2, and the same segment where only the total copy number of the sample is known:
     * <pre>
     * #CHROM  POS  ID  REF  ALT          QUAL  FILTER  INFO                 FORMAT  sample
     * chr1    100  .   T    {@literal <CNV>,<CNV>}  .     .       SVLEN=30,30;CN=1,2   GT:CN   1/2:3
     * chr1    100  .   T    {@literal <CNV>}        .     .       SVLEN=30             GT:CN   .:3
     *
     * vcfConverter.convertCopyNumber(chr1, "", 100, 130, "T", "{@literal <CNV>}", AlleleCopyNumber.of(1));
     * vcfConverter.convertCopyNumber(chr1, "", 100, 130, "T", "{@literal <CNV>}", AlleleCopyNumber.of(2));
     * vcfConverter.convertCopyNumber(chr1, "", 100, 130, "T", "{@literal <CNV>}", AlleleCopyNumber.unknown());
     * </pre>
     * Note the following when reading the values from a VCF record:
     * <ul>
     *     <li>The SVLEN of a copy number allele is the length of the segment, so the end is POS + SVLEN. Before VCF 4.4
     *     SVLEN could be negative for a loss of copy number, so take its absolute value. Where SVLEN is missing, use the
     *     END field.</li>
     *     <li>The copy number is that of the allele, the INFO CN field of VCF 4.4 onwards. Before VCF 4.4 the INFO CN
     *     field describes the segment containing a breakend, so should not be used. The FORMAT CN field is the total
     *     copy number of a sample and is <em>not</em> the copy number of the allele. This belongs with the genotype of
     *     the sample.</li>
     *     <li>Where the copy number of the allele is not known, use {@link AlleleCopyNumber#unknown()} and the copy
     *     number stated by the alt allele, if any, will be used, e.g. 0 for {@literal <CN0>}.</li>
     *     <li>From VCF 4.4 the INFO CN field is a float. An {@link AlleleCopyNumber} is a whole number of copies, so
     *     read a fractional copy number, such as 2.6, using {@link AlleleCopyNumber#ofEstimate(double, double, double)}.
     *     This rounds it with a confidence interval covering the whole numbers either side, i.e. 3 with a confidence
     *     interval of (-1, 0).</li>
     *     <li>The CICN field gives the bounds of the copy number relative to the copy number, as for CIPOS. From VCF 4.4
     *     it contains a pair of values for each alt allele.</li>
     *     <li>A {@literal <DEL>} or {@literal <DUP>} allele with an SVCLAIM of D is a copy number allele, which VCF 4.5
     *     states "should be treated as {@literal <CNV>} alleles that implicitly define INFO CN=0 and CN=2". Use this
     *     method with {@link AlleleCopyNumber#unknown()} for these. A {@literal <DEL>} or {@literal <DUP>} with an
     *     SVCLAIM of J or DJ, or without an SVCLAIM, claims a breakpoint, so use a {@linkplain #convertSymbolic} method
     *     for these.</li>
     * </ul>
     *
     * @param contig                       the contig of the VCF record
     * @param id                           the ID of the VCF record
     * @param pos                          the POS of the VCF record
     * @param ciPos                        the confidence interval around the pos (CIPOS)
     * @param end                          the end of the segment, POS + SVLEN
     * @param ciEnd                        the confidence interval around the end (CIEND, or CILEN from VCF 4.5)
     * @param ref                          the REF allele of the VCF record
     * @param alt                          a single copy number ALT allele of the VCF record
     * @param copyNumber                   the copy number of the allele (INFO CN) and its confidence interval (CICN),
     *                                     or {@link AlleleCopyNumber#unknown()}
     * @throws IllegalArgumentException when supplied with a multi-allelic alt allele or an alt allele which is not a
     *                                  copy number allele
     * @since 2.0.0
     */
    public GenomicCopyNumberVariant convertCopyNumber(Contig contig, String id, int pos, ConfidenceInterval ciPos, int end, ConfidenceInterval ciEnd, String ref, String alt, AlleleCopyNumber copyNumber) {
        if (alt.contains(",")) {
            throw new IllegalArgumentException("Illegal multi-allelic alt allele '" + alt + "'");
        }
        Coordinates coordinates = Coordinates.of(CoordinateSystem.ONE_BASED, pos, ciPos, end, ciEnd);
        GenomicCopyNumberVariant copyNumberVariant = GenomicCopyNumberVariant.of(contig, id, Strand.POSITIVE, coordinates, ref, alt, copyNumber);
        return variantTrimmer.trimVariant(copyNumberVariant);
    }

    /**
     * Splits the INFO column of a VCF record into its fields, for use with {@link #convertAllele} and
     * {@link VcfRepeatParser} when the record has not been read by a VCF parsing library. The values of each field are
     * split on the comma, and a flag field, which has no value, has an empty list. Split the INFO column once for each
     * record and use the result for each of its ALT alleles:
     * <pre>
     * // chr1 100 . T {@literal <CNV>,<CNV>} . . SVLEN=30,30;CN=1,2
     * Map{@literal <String, List<String>>} info = VcfConverter.parseInfo("SVLEN=30,30;CN=1,2");
     * List{@literal <String>} alts = List.of("{@literal <CNV>}", "{@literal <CNV>}");
     * for (int i = 0; i {@literal <} alts.size(); i++) {
     *     vcfConverter.convertAllele(chr1, "", 100, "T", alts, i, info::get);
     * }
     * </pre>
     *
     * @param info the INFO column of a VCF record
     * @return a map of the INFO field keys to their values, in the order found in the record
     * @since 2.0.0
     */
    public static Map<String, List<String>> parseInfo(String info) {
        return VcfInfo.parseInfo(info);
    }

    /**
     * Returns the {@link GenomicVariant} described by an ALT allele of a VCF record, from the unparsed ALT and INFO
     * columns. This is the simplest way to convert a record, for example one with a single ALT allele from a file
     * without FORMAT fields or with a single sample:
     * <pre>
     * // chr1 100 . T {@literal <DEL>} . PASS SVLEN=205;CIPOS=-56,20
     * Optional{@literal <GenomicVariant>} deletion = vcfConverter.convertAllele(chr1, "", 100, "T", "{@literal <DEL>}", 0, "SVLEN=205;CIPOS=-56,20");
     * </pre>
     * The ALT and INFO columns are split each time this is called, so for a record with several ALT alleles use
     * {@link #parseInfo(String)} once and
     * {@link #convertAllele(Contig, String, int, String, List, int, Function)} for each allele. See that method for
     * details of how the alleles and INFO fields are read.
     *
     * @param contig   the contig of the VCF record
     * @param id       the ID of the VCF record
     * @param pos      the POS of the VCF record
     * @param ref      the REF allele of the VCF record
     * @param alts     the ALT column of the VCF record, e.g. {@literal <DEL>} or {@literal <CNV>,<CNV>}
     * @param altIndex the zero-based index of the ALT allele to convert
     * @param info     the INFO column of the VCF record
     * @return the variant described by the ALT allele, or an empty optional if the allele does not describe a variant
     * @throws IllegalArgumentException if the allele, or the INFO fields it requires, are not valid
     * @since 2.0.0
     */
    public Optional<GenomicVariant> convertAllele(Contig contig, String id, int pos, String ref, String alts, int altIndex, String info) {
        Objects.requireNonNull(alts, "alts must not be null");
        return convertAllele(contig, id, pos, ref, List.of(alts.split(",")), altIndex, VcfInfo.parseInfo(info)::get);
    }

    /**
     * Returns a {@link GenomicRepeatVariant} created from the VCF input value arguments for a tandem repeat allele,
     * with precise coordinates. See {@link #convertRepeat(Contig, String, int, ConfidenceInterval, int, ConfidenceInterval, String, String, RepeatAllele)}
     * for details.
     *
     * @throws IllegalArgumentException when supplied with a multi-allelic alt allele or a symbolic alt allele which is
     *                                  not a type of repeat
     */
    public GenomicRepeatVariant convertRepeat(Contig contig, String id, int pos, int end, String ref, String alt, RepeatAllele repeatAllele) {
        return convertRepeat(contig, id, pos, ConfidenceInterval.precise(), end, ConfidenceInterval.precise(), ref, alt, repeatAllele);
    }

    /**
     * Returns a {@link GenomicRepeatVariant} created from the VCF input value arguments for a tandem repeat allele.
     * This method accepts the two forms of repeat allele described in the tandem repeats section of the VCF 4.4 and
     * 4.5 specifications:
     * <ul>
     *     <li>A symbolic repeat allele, such as {@literal <CNV:TR>}, where the sequence of the allele is not known.
     *     The ref allele is the padding base at POS, which is handled according to the
     *     {@link VariantTrimmer.BaseRetentionStrategy} of the {@link VariantTrimmer} of this converter, as for the
     *     {@linkplain #convertSymbolic} methods.</li>
     *     <li>A sequence allele, where the ref allele is the sequence of the whole of the reference repeat tract and
     *     the alt allele is the sequence of the whole of the repeat allele. These are <em>not</em> trimmed, as the
     *     variant would then only describe the inserted or deleted bases. A VCF record which only describes these,
     *     such as an insertion within the repeat tract, should use {@link #convert} instead.</li>
     * </ul>
     * For example, given a reference with a (CAG)10 repeat at positions 101 to 130, the following records both
     * describe an expansion to (CAG)30:
     * <pre>
     * #CHROM  POS  ID  REF          ALT          QUAL  FILTER  INFO
     * chr1    100  .   T            {@literal <CNV:TR>}     .     .       SVLEN=30;RUS=CAG;RUC=30
     * chr1    101  .   CAGCAG...x10 CAGCAG...x30 .     .       .
     *
     * RepeatAllele cag30 = RepeatAllele.of(RepeatSequence.of("CAG", 30));
     * vcfConverter.convertRepeat(chr1, "", 100, 130, "T", "{@literal <CNV:TR>}", cag30);
     * vcfConverter.convertRepeat(chr1, "", 101, 130, "CAGCAG...x10", "CAGCAG...x30", cag30);
     * </pre>
     * Note the following when reading the values from a VCF record:
     * <ul>
     *     <li>The SVLEN of a {@literal <CNV:TR>} allele is the length of the reference repeat tract and <em>not</em>
     *     the difference in length of the allele. The end is therefore POS + SVLEN. The
     *     {@link GenomicRepeatVariant#changeLength()} is calculated from the repeat sequences.</li>
     *     <li>A repeat which is not present in the reference has an empty reference repeat tract, so the end is
     *     the same as POS. The specification states that the SVLEN of these should be 1.</li>
     *     <li>The RUS, RUL, RUC and CIRUC fields contain the values for all the alt alleles of the record. The RN
     *     field contains the number of repeat sequences for each alt allele, which the caller needs to use in order
     *     to provide only the repeat sequences for the alt allele being converted. {@link VcfRepeatParser} will do
     *     this.</li>
     *     <li>The RUC is a float. A {@link RepeatSequence} requires a whole number of repeat units, so an estimated
     *     count should be rounded and a part of a unit provided as a further repeat sequence.</li>
     * </ul>
     *
     * @param contig          the contig of the VCF record
     * @param id              the ID of the VCF record
     * @param pos             the POS of the VCF record
     * @param ciPos           the confidence interval around the pos (CIPOS)
     * @param end             the end position of the reference repeat tract. For a {@literal <CNV:TR>} allele this is
     *                        POS + SVLEN, or POS if the repeat is not present in the reference.
     * @param ciEnd           the confidence interval around the end (CIEND)
     * @param ref             the REF allele of the VCF record
     * @param alt             a single ALT allele of the VCF record. This must be either a symbolic repeat allele, such
     *                        as {@literal <CNV:TR>}, or the sequence of the whole repeat allele.
     * @param repeatAllele    the repeat sequences, in order, describing the alt allele
     * @throws IllegalArgumentException when supplied with a multi-allelic alt allele or a symbolic alt allele which is
     *                                  not a type of repeat
     * @since 2.0.0
     */
    public GenomicRepeatVariant convertRepeat(Contig contig, String id, int pos, ConfidenceInterval ciPos, int end, ConfidenceInterval ciEnd, String ref, String alt, RepeatAllele repeatAllele) {
        if (alt.contains(",")) {
            throw new IllegalArgumentException("Illegal multi-allelic alt allele '" + alt + "'");
        }
        Coordinates coordinates = Coordinates.of(CoordinateSystem.ONE_BASED, pos, ciPos, end, ciEnd);
        GenomicRepeatVariant repeatVariant = GenomicRepeatVariant.of(contig, id, Strand.POSITIVE, coordinates, ref, alt, repeatAllele);
        // only the padding base of a symbolic allele is removed, the sequence of a resolved repeat tract is left whole
        return variantTrimmer.trimVariant(repeatVariant);
    }

    /**
     * Returns the {@link GenomicVariant} described by an ALT allele of a VCF record. The kind of variant is chosen
     * from the ALT allele, and the values it needs are read from the INFO fields:
     * <table>
     *     <caption>The kind of variant for each ALT allele</caption>
     *     <tr><th>ALT allele</th><th>Kind</th><th>INFO fields</th></tr>
     *     <tr><td>A sequence, e.g. {@code T}</td><td>{@link GenomicSequenceVariant}</td><td>none</td></tr>
     *     <tr><td>A breakend, e.g. {@literal C[2:321682[} or {@literal C.}</td><td>{@link GenomicBreakendVariant}</td><td>MATEID, EVENT, CIPOS, CIEND</td></tr>
     *     <tr><td>A tandem repeat, {@literal <CNV:TR>} or {@literal <STRn>}</td><td>{@link GenomicRepeatVariant}</td><td>as read by {@link VcfRepeatParser#parse}, CIPOS, CIEND</td></tr>
     *     <tr><td>A copy number, e.g. {@literal <CNV>}, {@literal <CNV:GAIN>} or {@literal <CN0>}, or a {@literal <DEL>} or {@literal <DUP>} with an SVCLAIM of D</td><td>{@link GenomicCopyNumberVariant}</td><td>SVLEN or END, CN, CICN, CIPOS, CIEND or CILEN, SVCLAIM</td></tr>
     *     <tr><td>Any other symbolic allele, e.g. {@literal <DEL>} with an SVCLAIM of J, DJ or none</td><td>{@link GenomicSymbolicVariant}</td><td>SVLEN or END, CIPOS, CIEND or CILEN, SVCLAIM</td></tr>
     *     <tr><td>{@code .}, {@code *}, {@literal <*>} or {@literal <NON_REF>}</td><td>none, as these do not describe a variant</td><td>none</td></tr>
     * </table>
     * The INFO fields are only read for symbolic and breakend alleles, so converting the sequence alleles which make up
     * most of a VCF file does not require them to be parsed. The fields are read as defined from VCF 4.4, while
     * accepting records written to earlier versions of the specification:
     * <ul>
     *     <li>SVLEN is the number of bases deleted, duplicated or inserted, the length of an inversion, or the length of
     *     the segment of a copy number allele. Before VCF 4.4 this was the difference in length of the alleles, so the
     *     absolute value is used. Where SVLEN is missing, or is 0 as for an inversion before VCF 4.4, the length is
     *     taken from END. The changeLength of a
     *     {@literal <DEL>} is therefore -SVLEN, that of a {@literal <DUP>} or {@literal <INS>} is SVLEN and that of an
     *     {@literal <INV>} is 0. Any other symbolic allele, such as {@literal <BND>}, has a changeLength of 0.</li>
     *     <li>SVLEN, MATEID, EVENT, SVCLAIM and CN have a value for each ALT allele, and CIPOS, CIEND, CILEN and CICN a
     *     pair of values for each ALT allele. Before VCF 4.4 some of these had a single value, or pair of values, for
     *     the record, which is then used for each ALT allele.</li>
     *     <li>A {@literal <DEL>} or {@literal <DUP>} with an SVCLAIM of D is a claim of a change in the abundance of
     *     the segment, which VCF 4.5 states "should be treated as {@literal <CNV>} alleles that implicitly define INFO
     *     CN=0 and CN=2". These are a {@link GenomicCopyNumberVariant}, keeping the {@literal <DEL>} or
     *     {@literal <DUP>} alt allele. With an SVCLAIM of J or DJ these claim a breakpoint, a deletion or tandem
     *     duplication of the sequence, and are a {@link GenomicSymbolicVariant}, as are those without an SVCLAIM, which
     *     is only required from VCF 4.4.</li>
     *     <li>The end of a symbolic allele is POS + SVLEN, except for an {@literal <INS>} which ends at the end of the
     *     REF allele. Where CIEND is missing, the confidence interval of the end is assumed to match the CIPOS, as the
     *     VCF 4.4 and 4.5 specifications state. As the end is inferred from SVLEN, it is widened by the CILEN of VCF 4.5
     *     where present, other than for an {@literal <INS>} where this describes the length of the inserted sequence.
     *     The CIEND of a breakend is the confidence interval of its mate and is not assumed to match the CIPOS.</li>
     *     <li>CN is the copy number of the ALT allele, as defined from VCF 4.4. This is a float, so a fractional copy
     *     number is rounded to the nearest whole number with a confidence interval covering the whole numbers either
     *     side, e.g. 2.6 is 3 with a confidence interval of (-1, 0). CICN is relative to the CN. Where CN is missing the
     *     copy number is unknown, unless stated by the ALT allele, e.g. {@literal <CN0>}. Before VCF 4.4, CN was a
     *     single value describing the segment containing a breakend, and this is ignored for a record with more than
     *     one ALT allele.</li>
     * </ul>
     * Values from the FORMAT fields of a sample, such as the total copy number in FORMAT CN, are not read. Variant
     * callers which write the values in other fields can be handled by the function, by returning the value of their
     * field for the key svart reads. For example, a caller writing the length of an insertion as SVINSLEN, or one
     * which wrote a total copy number in INFO CN before VCF 4.4, which should not be read as the copy number of the
     * allele.
     * <p>
     * The values of the INFO fields are provided by a function returning the values of a field for a key, so that this
     * class has no dependency on a VCF parsing library. With the HTSJDK this is
     * {@code key -> variantContext.getCommonInfo().getAttributeAsStringList(key, ".")}. For an unparsed INFO column, use
     * {@link #parseInfo(String)} once for the record and provide {@code info::get} for each of its ALT alleles. A field
     * which is not present may be returned as either null or an empty list.
     *
     * @param contig   the contig of the VCF record
     * @param id       the ID of the VCF record
     * @param pos      the POS of the VCF record
     * @param ref      the REF allele of the VCF record
     * @param alts     all the ALT alleles of the VCF record, in order
     * @param altIndex the zero-based index of the ALT allele to convert
     * @param info     a function returning the values of an INFO field of the record
     * @return the variant described by the ALT allele, or an empty optional if the allele does not describe a variant
     * @throws IllegalArgumentException if the allele, or the INFO fields it requires, are not valid
     * @since 2.0.0
     */
    public Optional<GenomicVariant> convertAllele(Contig contig, String id, int pos, String ref, List<String> alts, int altIndex, Function<String, List<String>> info) {
        Objects.requireNonNull(alts, "alts must not be null");
        Objects.requireNonNull(info, "info must not be null");
        Objects.checkIndex(altIndex, alts.size());
        String alt = alts.get(altIndex);
        if (NON_VARIANT_ALLELES.contains(alt)) {
            return Optional.empty();
        }
        if (!VariantType.isSymbolic(alt)) {
            return Optional.of(convert(contig, id, pos, ref, alt));
        }
        int altCount = alts.size();
        ConfidenceInterval ciPos = confidenceInterval(info, "CIPOS", altCount, altIndex);
        if (VariantType.isBreakend(alt)) {
            // This is the confidence interval of the mate, so it is not assumed to match the CIPOS when missing. VCF 4.4
            // and 4.5 records give the confidence interval of the mate in its own record.
            ConfidenceInterval ciEnd = confidenceInterval(info, "CIEND", altCount, altIndex);
            String mateId = Objects.requireNonNullElse(alleleValue(info, "MATEID", altCount, altIndex), "");
            String eventId = Objects.requireNonNullElse(alleleValue(info, "EVENT", altCount, altIndex), "");
            return Optional.of(convertBreakend(contig, id, pos, ciPos, ref, alt, ciEnd, mateId, eventId));
        }
        VariantType baseType = VariantType.parseType(alt).baseType();
        if (baseType == VariantType.REPEAT) {
            ConfidenceInterval ciEnd = endConfidenceInterval(info, altCount, altIndex, ciPos, true);
            VcfRepeatParser.VcfRepeat repeat = VcfRepeatParser.parse(pos, alts, altIndex, info);
            return Optional.of(convertRepeat(contig, id, pos, ciPos, repeat.end(), ciEnd, ref, alt, repeat.repeatAllele()));
        }
        if (baseType == VariantType.INS) {
            String svlen = alleleValue(info, "SVLEN", altCount, altIndex);
            if (svlen == null) {
                throw new IllegalArgumentException("SVLEN must be specified for an " + alt + " allele: '" + contig.name() + "-" + pos + "-" + ref + "-" + alt + "'");
            }
            int end = pos + ref.length() - 1;
            // the CILEN of an insertion is that of the length of the inserted sequence, which does not move the end
            ConfidenceInterval ciEnd = endConfidenceInterval(info, altCount, altIndex, ciPos, false);
            return Optional.of(convertSymbolic(contig, id, pos, ciPos, end, ciEnd, ref, alt, Math.abs(parseInt("SVLEN", svlen))));
        }
        int length = structuralVariantLength(contig, pos, ref, alt, info, altCount, altIndex);
        ConfidenceInterval ciEnd = endConfidenceInterval(info, altCount, altIndex, ciPos, true);
        if (baseType == VariantType.CNV || isAbundanceClaim(baseType, info, altCount, altIndex)) {
            AlleleCopyNumber copyNumber = alleleCopyNumber(info, altCount, altIndex);
            return Optional.of(convertCopyNumber(contig, id, pos, ciPos, pos + length, ciEnd, ref, alt, copyNumber));
        }
        int changeLength = switch (baseType) {
            case DEL -> -length;
            case DUP -> length;
            default -> 0;
        };
        return Optional.of(convertSymbolic(contig, id, pos, ciPos, pos + length, ciEnd, ref, alt, changeLength));
    }

    // The number of reference bases covered by a symbolic allele other than an insertion: the absolute SVLEN, or the
    // distance from POS to END where this is missing. Before VCF 4.4 the SVLEN of an inversion was the difference in
    // length of the alleles, i.e. 0, so END is also used for an SVLEN of 0. Only a type which is not deleted,
    // duplicated, inverted or copied is allowed neither, as for <BND>, in which case it covers the REF allele.
    private static int structuralVariantLength(Contig contig, int pos, String ref, String alt, Function<String, List<String>> info, int altCount, int altIndex) {
        String svlenValue = alleleValue(info, "SVLEN", altCount, altIndex);
        int svlen = svlenValue == null ? 0 : Math.abs(parseInt("SVLEN", svlenValue));
        if (svlen != 0) {
            return svlen;
        }
        String end = value(field(info, "END"), 0);
        if (end != null) {
            return parseInt("END", end) - pos;
        }
        if (svlenValue != null) {
            return 0;
        }
        return switch (VariantType.parseType(alt).baseType()) {
            case DEL, DUP, INV, CNV -> throw new IllegalArgumentException("SVLEN or END must be specified for an " + alt + " allele: '" + contig.name() + "-" + pos + "-" + ref + "-" + alt + "'");
            default -> ref.length() - 1;
        };
    }

    // The CIEND or, where this is missing, the CIPOS: "If CIEND is missing, it is assumed to match CIPOS". The END of a
    // symbolic allele is POS + SVLEN, so where its length is uncertain the end moves by the CILEN of VCF 4.5 as well.
    private static ConfidenceInterval endConfidenceInterval(Function<String, List<String>> info, int altCount, int altIndex, ConfidenceInterval ciPos, boolean endFromLength) {
        Bounds ciEnd = alleleBounds(info, "CIEND", altCount, altIndex);
        if (!ciEnd.isMissing()) {
            return confidenceInterval("CIEND", ciEnd);
        }
        ConfidenceInterval ciLen = endFromLength ? confidenceInterval(info, "CILEN", altCount, altIndex) : ConfidenceInterval.precise();
        return ConfidenceInterval.of(Math.addExact(ciPos.lowerBound(), ciLen.lowerBound()), Math.addExact(ciPos.upperBound(), ciLen.upperBound()));
    }

    // "<DEL> and <DUP> copy number (SVCLAIM=D) alleles should be treated as <CNV> alleles that implicitly define INFO
    // CN=0 and CN=2, respectively". J and DJ claim a breakpoint, a deletion or tandem duplication of the sequence, as
    // does a record without SVCLAIM, which is required from VCF 4.4.
    private static boolean isAbundanceClaim(VariantType baseType, Function<String, List<String>> info, int altCount, int altIndex) {
        return (baseType == VariantType.DEL || baseType == VariantType.DUP) && "D".equals(alleleValue(info, "SVCLAIM", altCount, altIndex));
    }

    // The copy number of an ALT allele from the INFO CN and CICN fields. A fractional CN is rounded to the nearest
    // whole number, and its CICN outwards. A missing lower bound of the CICN is 0 and a missing upper bound is unbounded.
    private static AlleleCopyNumber alleleCopyNumber(Function<String, List<String>> info, int altCount, int altIndex) {
        List<String> cn = field(info, "CN");
        if (cn.size() != altCount) {
            // Before VCF 4.4 CN was a single value describing the segment containing a breakend
            if (cn.isEmpty() || cn.size() == 1) {
                return AlleleCopyNumber.unknown();
            }
            requireSize("CN", cn, altCount);
        }
        String value = value(cn, altIndex);
        if (value == null) {
            return AlleleCopyNumber.unknown();
        }
        double copyNumber = parseDouble("CN", value);
        if (copyNumber < 0 || Double.isInfinite(copyNumber)) {
            throw new IllegalArgumentException("Illegal CN value '" + value + "'. Expected a copy number of zero or greater");
        }
        Bounds cicn = alleleBounds(info, "CICN", altCount, altIndex);
        double lowerOffset = cicn.lower() == null ? 0 : parseDouble("CICN", cicn.lower());
        double upperOffset = cicn.upper() != null ? parseDouble("CICN", cicn.upper()) : cicn.isMissing() ? 0 : Double.POSITIVE_INFINITY;
        return AlleleCopyNumber.ofEstimate(copyNumber, lowerOffset, upperOffset);
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        VcfConverter that = (VcfConverter) o;
        return genomicAssembly.equals(that.genomicAssembly) && variantTrimmer.equals(that.variantTrimmer) && vcfBreakendResolver.equals(that.vcfBreakendResolver);
    }

    @Override
    public int hashCode() {
        return Objects.hash(genomicAssembly, variantTrimmer, vcfBreakendResolver);
    }

    @Override
    public String toString() {
        return "VcfConverter{" +
                "genomicAssembly=" + genomicAssembly.name() +
                ", variantTrimmer=" + variantTrimmer +
                '}';
    }
}
