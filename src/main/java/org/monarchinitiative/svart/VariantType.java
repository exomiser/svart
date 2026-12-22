package org.monarchinitiative.svart;

import org.monarchinitiative.svart.sequence.NucleotideSeq;

import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;

/**
 * VariantType follows the VCF types for structural variants or child terms of
 * <a href="http://www.sequenceontology.org/browser/current_svn/term/SO:0001059">sequence_alteration</a> from the
 * Sequence Ontology (SO), when not specified in VCF. These mostly match-up well, however there are a few terms
 * for sequence variants (i.e. those with a known sequence) which do not have a VCF-specified type e.g. SNV, MNV, DELINS.
 * In these cases the SO definition is followed.
 *
 * @author Jules Jacobsen <j.jacobsen@qmul.ac.uk>
 */
public enum VariantType {

    // default unrecognised type
    UNKNOWN,

    // Each type is declared with its parent type, if it has one, and the labels it is known by in an ALT allele, if any.
    // This declaration is all that is needed for a type to be parsed by #parseType(String) and to be placed in the
    // hierarchy returned by #baseType() and #subType(). e.g. DEL("DEL"), DEL_ME(DEL, "DEL:ME"),

    // encompasses all 'non-structural' variants, i.e. SNV, MNV, INDEL < 50 bases
    // n.b. there are differences in definitions of how big a structural variant is ranging from
    // >= 50 (An integrated map of structural variation in 2,504 human genomes https://www.nature.com/articles/nature15394,
    //   A structural variation reference for medical and population genetics https://www.nature.com/articles/s41586-020-2287-8)
    // >150 (HTSJDK VariantContext.MAX_ALLELE_SIZE_FOR_NON_SV)
    // >=1000 (Jannovar VariantAnnotator)

    /**
     * SO:0001483 - SNVs are single nucleotide positions in genomic DNA at which different sequence alternatives exist.
     */
    SNV("SNV", "SNP"),

    /**
     * SO:0001013 - A multiple nucleotide polymorphism with alleles of common length > 1, for example AAA/TTT.
     */
    MNV("MNV", "MNP"),

    /**
     * SO:1000032 - A sequence alteration which included an insertion and a deletion, affecting 2 or more bases.
     */
    DELINS("DELINS"),

    // a symbolic allele of a type which is not recognised
    SYMBOLIC(UNKNOWN),

    // VCF standard reserved values for structural variants
    /**
     * SO:0000159 - The point at which one or more contiguous nucleotides were excised.
     */
    DEL("DEL"),
    DEL_ME(DEL, "DEL:ME"),
    DEL_ME_ALU(DEL_ME, "DEL:ME:ALU"),
    DEL_ME_LINE1(DEL_ME, "DEL:ME:LINE1"),
    DEL_ME_SVA(DEL_ME, "DEL:ME:SVA"),
    DEL_ME_HERV(DEL_ME, "DEL:ME:HERV"),

    /**
     * SO:0000667 - The sequence of one or more nucleotides added between two adjacent nucleotides in the sequence.
     */
    INS("INS"),
    INS_ME(INS, "INS:ME"),
    INS_ME_ALU(INS_ME, "INS:ME:ALU"),
    INS_ME_LINE1(INS_ME, "INS:ME:LINE1"),
    INS_ME_SVA(INS_ME, "INS:ME:SVA"),
    INS_ME_HERV(INS_ME, "INS:ME:HERV"),

    DUP("DUP"),
    DUP_TANDEM(DUP, "DUP:TANDEM"),
    DUP_INV_BEFORE(DUP, "DUP:INV-BEFORE"),
    DUP_INV_AFTER(DUP, "DUP:INV-AFTER"),

    INV("INV"),
    CNV("CNV"),
    // Copy number alleles stating the number of copies of the segment, like this: <CN0>, <CN2>. These are used by the
    // 1000 Genomes project and are matched as the closest type, in the same way as <STR56>.
    CN(CNV, "CN"),

    // a grouping for the repeat types - this is not a VCF type, so it has no label
    REPEAT,
    // VCF 4.4 addition for tandem repeat expansions
    // (https://samtools.github.io/hts-specs/VCFv4.4.pdf#subsection.5.7)
    CNV_TR(REPEAT, "CNV:TR"),
    // Short Tandem Repeat from ExpansionHunter. This is not part of the formal spec and is written with the number of
    // repeats, like this: <STR56>
    STR(REPEAT, "STR"),

    BND("BND"),
    // Translocation from Sniffles
    TRA(BND, "TRA"),

    // Non-canonical types used by other progs,

    // Canvas CNV types see: https://github.com/Illumina/canvas/wiki#output
    // These are found in the ID field: Canvas:GAIN,  Canvas:LOSS,  Canvas:LOH,  Canvas:COMPLEX
    // the SVTYPE=CNV
    CNV_GAIN(CNV, "CNV:GAIN"),
    CNV_LOSS(CNV, "CNV:LOSS"),
    CNV_LOH(CNV, "CNV:LOH"),
    CNV_COMPLEX(CNV, "CNV:COMPLEX");

    private static final Map<String, VariantType> TYPES_BY_LABEL;
    // used to find the closest type for a label where the longest label is the closest type, if not an exact match
    private static final List<String> LABELS_LONGEST_FIRST;

    static {
        Map<String, VariantType> typesByLabel = new HashMap<>();
        for (VariantType type : values()) {
            for (String label : type.labels) {
                VariantType other = typesByLabel.put(label, type);
                if (other != null) {
                    throw new IllegalStateException("Label '" + label + "' is declared by both " + other + " and " + type);
                }
            }
        }
        TYPES_BY_LABEL = Map.copyOf(typesByLabel);
        LABELS_LONGEST_FIRST = TYPES_BY_LABEL.keySet().stream()
                .sorted(Comparator.comparingInt(String::length).reversed())
                .toList();
    }

    private final VariantType parent;
    private final List<String> labels;
    private final VariantType baseType;
    private final VariantType subType;

    /**
     * @param labels the labels of this type in an ALT allele, without the angle brackets e.g. {@literal DEL:ME}
     */
    VariantType(String... labels) {
        this(null, labels);
    }

    /**
     * @param parent the type that this is a more specific type of, or null if there is none
     * @param labels the labels of this type in an ALT allele, without the angle brackets e.g. {@literal DEL:ME}
     */
    VariantType(VariantType parent, String... labels) {
        this.parent = parent;
        this.labels = List.of(labels);
        // the top of the hierarchy e.g. DEL for DEL, DEL_ME and DEL_ME_ALU
        this.baseType = parent == null ? this : parent.baseType;
        // the type directly below the top of the hierarchy e.g. DEL_ME for DEL_ME and DEL_ME_ALU. A base type has no
        // type above it, so its subType is itself.
        this.subType = parent == null || parent.parent == null ? this : parent.subType;
    }

    /**
     * Parses the type from the ALT allele, with or without angle brackets e.g. {@literal <DEL:ME>} or {@literal DEL:ME}.
     * <p>
     * VCF does not precisely define the symbolic types, so an allele which starts with the label of a type and then
     * continues with something else returns the closest type e.g. {@literal <DEL:ME:SINE>} is a {@link #DEL_ME},
     * {@literal <INS:NOVEL>} is an {@link #INS} and {@literal <STR56>} is an {@link #STR}. This is a safer bet than
     * {@link #SYMBOLIC} or {@link #UNKNOWN}, which are returned for an allele where there is no closest type.
     *
     * @param alt the ALT allele
     * @return the {@link VariantType} of the ALT allele
     */
    public static VariantType parseType(String alt) {
        Objects.requireNonNull(alt);
        if (alt.isEmpty()) {
            return UNKNOWN;
        }
        String label = trimAngleBrackets(alt);
        VariantType type = TYPES_BY_LABEL.get(label);
        if (type != null) {
            return type;
        }
        if (isBreakend(label)) {
            return BND;
        }
        // it's not a standard type, so try to find the longest known label prefix
        for (String known : LABELS_LONGEST_FIRST) {
            if (continuesFrom(known, label)) {
                return TYPES_BY_LABEL.get(known);
            }
        }
        // now we're clutching at straws
        return isSymbolic(alt) ? SYMBOLIC : UNKNOWN;
    }

    /**
     * Returns true if the label starts with the known label and then continues with something which is not part of
     * the same word e.g. DEL:ME:SINE, DUP/INS and STR56 continue from DEL:ME, DUP and STR, but INVDUP does not continue
     * from INV.
     */
    private static boolean continuesFrom(String known, String label) {
        return label.length() > known.length() && label.startsWith(known) && !Character.isLetter(label.charAt(known.length()));
    }


    /**
     * Returns the {@link VariantType} for the given ref/alt alleles. This method will determine whether the alleles
     * indicate small sequence variations such as SNP, MNV, INS, DEL or DELINS or if they indicate a large symbolic or
     * breakend allele. It is required that the input alleles conform to the VCF specification, although this method will
     * also handle fully-trimmed alleles where an INS or DEL contain an empty ref or alt allele. For small sequence variants,
     * this method will assign a DELINS type to variants which can be described as a deletion, followed by an insertion
     * event. For example A>GC is a deletion of the reference A followed by an insertion of a GC (a DELINS), whereas
     * A>AGC is an INS of bases GC and AGC>A is a DEL of bases GC.
     *
     * <p>Note that, balanced substitutions such as TG>CA or TGA>CGC are typed as MNV following the Sequence Ontology
     * definition <a href="http://www.sequenceontology.org/browser/current_svn/term/SO:0001013">SO:0001013</a>
     * "A multiple nucleotide polymorphism with alleles of common length > 1, for example AAA/TTT".
     * Similarly, DELINS also follows the <a href="http://www.sequenceontology.org/browser/current_svn/term/SO:1000032">SO:1000032</a>
     * definition "A sequence alteration which included an insertion and a deletion, affecting 2 or more bases".
     * The <a href="https://varnomen.hgvs.org/recommendations/DNA/variant/delins/">HGVS</a> definition of
     * DELINS - "changes involving two or more consecutive nucleotides are described as deletion/insertion (delins)
     * variants", would also include the MNV type.
     * </p>
     *
     * @param ref reference allele string e.g. [ATGCN]+
     * @param alt alternate allele string e.g. a symbolic allele, or a breakend replacement string, or match the regular
     *            expression^([ACGTNacgtn]+|\*|\.)$.
     * @return the {@link VariantType} calculated from the REF and ALT allele.
     */
    public static VariantType parseType(String ref, String alt) {
        if (isSymbolic(alt)) {
            return parseType(alt);
        }
        final int refLength = ref.length();
        final int altLength = alt.length();
        // SNV SO:0001483 - SNVs are single nucleotide positions in genomic DNA at which different sequence alternatives exist.
        if (refLength == altLength && refLength == 1) {
            return VariantType.SNV;
        }
        // MNV SO:0001013 - A multiple nucleotide polymorphism with alleles of common length > 1, for example AAA/TTT.
        if (refLength == altLength && refLength > 1) {
            // INV SO:1000036 - A continuous nucleotide sequence is inverted in the same position.
            if (isInversion(ref, alt)) {
                return VariantType.INV;
            }
            return VariantType.MNV;
        }
        // DEL SO:0000159 - The point at which one or more contiguous nucleotides were excised.
        // ATC>AT, AT>A or A> == DEL - handle untrimmed cases too
        // check start and end of ref in case of flipping to opposite strands e.g. AG>A becomes CT>T
        if (altLength < refLength && (ref.startsWith(alt) || ref.endsWith(alt))) {
            return DEL;
        }
        // INS SO:0000667 - The sequence of one or more nucleotides added between two adjacent nucleotides in the sequence.
        // >A or A>AT, AT>ATC == INS - handle untrimmed cases too
        // check start and end of alt in case of flipping to opposite strands e.g. A>AG becomes T>CT
        if (refLength < altLength && (alt.startsWith(ref) || alt.endsWith(ref))) {
            return INS;
        }
        // DELINS SO:1000032 - A sequence alteration which included an insertion and a deletion, affecting 2 or more bases.
        //  ATG>TC, AT>TCA  == DELINS (i.e. a deletion followed by an insertion)
        return DELINS;
    }

    /**
     * Requires both ref and alt are <b>of equal length</b>
     * @param ref
     * @param alt
     * @return
     */
    private static boolean isInversion(String ref, String alt) {
        // check first and last bases are rev complement before checking the entire sequence
        if (isReverseComplement(ref.charAt(0), alt.charAt(alt.length() -1)) && isReverseComplement(ref.charAt(ref.length() -1), alt.charAt(0))) {
            if (ref.length() == 2) {
                // Already checked the sequences are reverse complemented, although here AT -> AT, GC -> GC, so these are actually not variations!
                // Other dinucleotide combinations are true inversions GA -> TC, CT -> AG
                return true;
            }
            return NucleotideSeq.reverseComplement(ref).equalsIgnoreCase(alt);
        }
        return false;
    }

    private static boolean isReverseComplement(char c, char c1) {
        return switch (c) {
            case 'A', 'a' -> c1 == 'T' || c1 == 't';
            case 'T', 't' -> c1 == 'A' || c1 == 'a';
            case 'C', 'c' -> c1 == 'G' || c1 == 'g';
            case 'G', 'g' -> c1 == 'C' || c1 == 'c';
            case 'N', 'n' -> c1 == 'N' || c1 == 'n';
            default -> false;
        };
    }

    public static boolean isSymbolic(String allele) {
        return isLargeSymbolic(allele) || isBreakend(allele);
    }

    public static boolean isBreakend(String allele) {
        return isSingleBreakend(allele) || isMatedBreakend(allele);
    }

    public static boolean isLargeSymbolic(String allele) {
        return allele.length() > 1 && (allele.charAt(0) == '<' && allele.charAt(allele.length() - 1) == '>');
    }

    public static boolean isSingleBreakend(String allele) {
        return allele.length() > 1 && (allele.charAt(0) == '.' || allele.charAt(allele.length() - 1) == '.' ) && !isMatedBreakend(allele);
    }

    public static boolean isMatedBreakend(String allele) {
        return allele.length() > 1 && (allele.contains("[") || allele.contains("]"));
    }

    public static VariantType validateType(String ref, String alt, VariantType variantType) {
        VariantType expected = parseType(ref, alt);
        if (variantType == expected) {
            return variantType;
        }
        throw new IllegalArgumentException("Variant type " + variantType + " not consistent with variant " + ref + "-" + alt);
    }

    public static String requireNonSymbolic(String alt) {
        if (alt == null || isSymbolic(alt)) {
            throw new IllegalArgumentException("Illegal symbolic alt allele '" + alt + "'");
        }
        if (alt.contains(",")) {
            throw new IllegalArgumentException("Illegal multi-allelic alt allele '" + alt + "'");
        }
        return alt;
    }

    /**
     * Checks the input allele string is a symbolic allele where symbolic includes structural variants of the form <DEL>,
     * <INS> or uses breakend notation e.g. A[1:12345[ or A. or .A
     * @param alt an alt allele string
     * @return the input alt allele
     * @throws IllegalArgumentException for an incorrect alt allele string
     */
    public static String requireSymbolic(String alt) {
        if (alt == null || !isSymbolic(alt)) {
            throw new IllegalArgumentException("Illegal non-symbolic alt allele '" + alt + "'");
        }
        return alt;
    }

    public static String requireBreakend(String alt) {
        if (alt == null || !isBreakend(alt)) {
            throw new IllegalArgumentException("Illegal non-breakend alt allele '" + alt + "'");
        }
        return alt;
    }

    public static String requireNonBreakend(String alt) {
        if (alt == null || VariantType.isBreakend(alt)) {
            throw new IllegalArgumentException("Illegal breakend allele '" + alt + "'");
        }
        return alt;
    }

    /**
     * Returns true if the provided allele matches the string '*'. This is defined in VCF 4.3 as "allele missing due to
     * overlapping deletion"
     *
     * @param allele
     * @return true if the input allele equals '*'
     */
    public static boolean isMissingUpstreamDeletion(String allele) {
        return allele.equals("*");
    }

    /**
     * Returns true if the provided allele matches the string '.'. This is defined in VCF 4.3 as missing or "no  variant"
     *
     * @param allele
     * @return
     */
    public static boolean isMissing(String allele) {
        return allele.equals(".");
    }

    private static String trimAngleBrackets(String value) {
        if (value.startsWith("<") && value.endsWith(">")) {
            return value.substring(1, value.length() - 1);
        }
        return value;
    }

    public VariantType baseType() {
        return baseType;
    }

    public VariantType subType() {
        return subType;
    }

}
