package org.monarchinitiative.svart;

import org.monarchinitiative.svart.variant.*;
import org.monarchinitiative.svart.vcf.VcfBreakendFormatter;
import org.monarchinitiative.svart.vcf.VcfBreakendResolver;
import org.monarchinitiative.svart.vcf.VcfConverter;

import java.util.Comparator;

/**
 * A {@link GenomicVariant} represents a variation of the sequence of a {@link GenomicRegion}. It is the key abstraction
 * for representing genomic variation. The {@link GenomicVariant} mostly follows VCF naming conventions for easy interoperability
 * between the VCF file format and a program attempting to use these for an analysis. The {@link GenomicVariant} provides
 * methods to switch the strand or coordinate system of the instance as well as more usual methods for describing the
 * length and type of the variant.
 * <p>
 * For example the following VCF record can be converted into a {@link GenomicVariant} like so:
 * <pre>
 * #CHROM  POS       ID        REF   ALT    QUAL  FILTER  INFO
 * 5       16508565  rs332811  T     C      200   PASS
 *
 * Contig chr5 = GenomicAssemblies.GRCh38p13().contigByName("5");
 * Coordinates pos = Coordinates.oneBased(16508565, 16508565);
 * GenomicVariant variant = GenomicVariant.of(chr5, "rs332811", Strand.POSITIVE, pos, "T", "C");
 * </pre>
 *
 * This class provides overloaded static factory methods ({@linkplain GenomicVariant#of}) which allow for easy creation of instances
 * using default implementations. These implementations provide validation of the input coordinates within the bounds
 * of the contig on which the variant is located and also of the changelength. Moreover, they will dynamically choose
 * the most suitable representation for the variables provided which could produce significant memory savings and object
 * allocation. Given this it is <em>highly</em> recommended to use the static factory method on this interface.
 * <p>
 * In general, it is recommended that applications use the HTSJDK to parse the VCF file and then convert the alleles into
 * {@link GenomicVariant} using the {@link VcfConverter} as this will coordinate trimming
 * and creation of {@link GenomicVariant} objects.
 * <p>
 * A {@link GenomicVariant} is always one of five kinds:
 * <ul>
 *     <li>a {@link GenomicSequenceVariant}, where the REF and ALT sequences are known</li>
 *     <li>a {@link GenomicSymbolicVariant}, where the ALT allele is a symbol such as {@literal <DEL>}</li>
 *     <li>a {@link GenomicBreakendVariant}, which joins two {@link GenomicBreakend}</li>
 *     <li>a {@link GenomicCopyNumberVariant}, which describes the number of copies of a segment carried by a copy
 *     number allele, such as {@literal <CNV>}</li>
 *     <li>a {@link GenomicRepeatVariant}, which describes the repeat structure of a tandem repeat allele, such as
 *     {@literal <CNV:TR>}</li>
 * </ul>
 * As this interface is sealed, a {@code switch} over these kinds does not need a default case:
 * <pre>
 * String kind = switch (variant) {
 *     case GenomicSequenceVariant sequenceVariant -> "sequence";
 *     case GenomicSymbolicVariant symbolicVariant -> "symbolic";
 *     case GenomicBreakendVariant breakendVariant -> "breakend";
 *     case GenomicCopyNumberVariant copyNumberVariant -> "copy number";
 *     case GenomicRepeatVariant repeatVariant -> "repeat";
 * };
 * </pre>
 * Classes needing to add data to a variant should implement {@link GenomicVariantWrapper}.
 * <p>
 * The static factory methods on this interface create sequence and symbolic variants. Tandem repeat variants are
 * created using {@link GenomicRepeatVariant#of} or {@link VcfConverter#convertRepeat}, as they require the repeat
 * sequences of the allele. The static factory methods on this interface will throw an
 * {@link IllegalArgumentException} if given a symbolic tandem repeat allele, such as {@literal <CNV:TR>} or
 * {@literal <STR12>}. Likewise, copy number variants are created using {@link GenomicCopyNumberVariant#of} or
 * {@link VcfConverter#convertCopyNumber}, as they have a copy number rather than a changeLength, and the static factory
 * methods on this interface will throw an {@link IllegalArgumentException} if given a copy number allele, such as
 * {@literal <CNV>} or {@literal <CN0>}. Breakend ALT alleles (e.g.
 * {@literal C[2:321682[} or {@literal C.}) use a unique format to describe the mate of the current break and are only
 * represented by the {@link GenomicBreakendVariant} and its companion {@link GenomicBreakend}. These are created using
 * {@link VcfConverter#convertBreakend} or the {@link VcfBreakendResolver} and the static factory methods on this
 * interface will throw an {@link IllegalArgumentException} if given one. The {@link VcfBreakendFormatter} will convert
 * a {@link GenomicBreakendVariant} back to its VCF representation. The symbolic {@literal <BND>} and {@literal <TRA>}
 * can be represented by a {@link GenomicSymbolicVariant}, but in this case they cannot describe the mate breakend.
 *
 * @author Jules Jacobsen <j.jacobsen@qmul.ac.uk>
 * @author Daniel Danis <daniel.danis@jax.org>
 */
public sealed interface GenomicVariant extends GenomicRegion permits GenomicSequenceVariant, GenomicSymbolicVariant, GenomicBreakendVariant, GenomicCopyNumberVariant, GenomicRepeatVariant {

    String id();

    /**
     * @return String with the reference allele in the variant, without common
     * suffix or prefix to reference allele.
     */
    String ref();

    /**
     * @return String with the alternative allele in the variant, without common
     * suffix or prefix to reference allele.
     */
    String alt();

    int changeLength();

    @Override
    GenomicVariant withStrand(Strand other);

    @Override
    GenomicVariant withCoordinateSystem(CoordinateSystem coordinateSystem);

    @Override
    default GenomicVariant toZeroBased() {
        return withCoordinateSystem(CoordinateSystem.ZERO_BASED);
    }

    @Override
    default GenomicVariant toOneBased() {
        return withCoordinateSystem(CoordinateSystem.ONE_BASED);
    }

    @Override
    default GenomicVariant toOppositeStrand() {
        return withStrand(strand().opposite());
    }

    @Override
    default GenomicVariant toPositiveStrand() {
        return withStrand(Strand.POSITIVE);
    }

    @Override
    default GenomicVariant toNegativeStrand() {
        return withStrand(Strand.NEGATIVE);
    }

    default VariantType variantType() {
        return VariantType.parseType(ref(), alt());
    }

    default boolean isSymbolic() {
        return VariantType.isSymbolic(alt());
    }

    default boolean isBreakend() {
        return VariantType.isBreakend(alt()) || variantType() == VariantType.BND || variantType() == VariantType.TRA;
    }

    static Comparator<GenomicVariant> naturalOrder() {
        return GenomicComparators.GenomicVariantNaturalOrderComparator.INSTANCE;
    }

    default int compareTo(GenomicVariant o) {
        return GenomicVariant.compare(this, o);
    }

    static int compare(GenomicVariant x, GenomicVariant y) {
        int result = GenomicInterval.compare(x, y);
        if (result == 0) {
            result = x.ref().compareTo(y.ref());
        }
        if (result == 0) {
            result = Integer.compare(x.changeLength(), y.changeLength());
        }
        if (result == 0) {
            result = x.alt().compareTo(y.alt());
        }
        if (result == 0) {
            result = CoordinateSystem.compare(x.coordinateSystem(), y.coordinateSystem());
        }
        return result;
    }

    static GenomicSequenceVariant of(Contig contig, Strand strand, Coordinates coordinates, String ref, String alt) {
        return of(contig, "", strand, coordinates, ref, alt);
    }

    static GenomicSequenceVariant of(Contig contig, String id, Strand strand, Coordinates coordinates, String ref, String alt) {
        requireLengthIfSymbolic(alt);
        return GenomicSequenceVariant.of(contig, id, strand, coordinates, ref, alt);
    }

    static GenomicSequenceVariant of(Contig contig, Strand strand, CoordinateSystem coordinateSystem, int start, String ref, String alt) {
        return of(contig, "", strand, coordinateSystem, start, ref, alt);
    }

    static GenomicSequenceVariant of(Contig contig, String id, Strand strand, CoordinateSystem coordinateSystem, int start, String ref, String alt) {
        requireLengthIfSymbolic(alt);
        return GenomicSequenceVariant.of(contig, id, strand, coordinateSystem, start, ref, alt);
    }

    static GenomicVariant of(Contig contig, Strand strand, Coordinates coordinates, String ref, String alt, int changeLength) {
        return of(contig, "", strand, coordinates, ref, alt, changeLength);
    }

    static GenomicVariant of(Contig contig, String id, Strand strand, Coordinates coordinates, String ref, String alt, int changeLength) {
        if (!VariantType.isSymbolic(alt)) {
            return of(contig, id, strand, coordinates, ref, alt);
        }
        VariantType.requireNonBreakend(alt);
        return GenomicSymbolicVariant.of(contig, id, strand, coordinates, ref, alt, changeLength);
    }

    static GenomicVariant of(Contig contig, Strand strand, CoordinateSystem coordinateSystem, int start, int end, String ref, String alt, int changeLength) {
        return of(contig, "", strand, coordinateSystem, start, end, ref, alt, changeLength);
    }

    static GenomicVariant of(Contig contig, String id, Strand strand, CoordinateSystem coordinateSystem, int start, int end, String ref, String alt, int changeLength) {
        if (!VariantType.isSymbolic(alt)) {
            return of(contig, id, strand, coordinateSystem, start, ref, alt);
        }
        VariantType.requireNonBreakend(alt);
        Coordinates coordinates = Coordinates.of(coordinateSystem, start, end);
        return GenomicSymbolicVariant.of(contig, id, strand, coordinates, ref, alt, changeLength);
    }

    private static void requireLengthIfSymbolic(String alt) {
        if (VariantType.isSymbolic(alt)) {
            throw new IllegalArgumentException("Missing changeLength for symbolic alt allele " + alt);
        }
    }

    // utility methods
    static String validateRefAllele(String ref) {
        return validateAllele(ref, true);
    }

    static String validateAltAllele(String alt) {
        if (alt.length() == 1 && (alt.charAt(0) == '*' || alt.charAt(0) == '.')) {
            return AlleleCache.cacheAllele(alt);
        }
        return VariantType.isSymbolic(alt) ? alt : validateAllele(alt, false);
    }

    private static String validateAllele(String allele, boolean isRef) {
        for (int i = 0; i < allele.length(); i++) {
            if (!validAlleleChar(allele.charAt(i))) {
                throw new IllegalArgumentException("Illegal " + (isRef ? "ref" : "alt") + " allele: " + allele);
            }
        }
        return AlleleCache.cacheAllele(allele);
    }

    private static boolean validAlleleChar(char c) {
        return switch (c) {
            case 'A', 'a', 'T', 't', 'C', 'c', 'G', 'g', 'N', 'n' -> true;
            default -> false;
        };
    }

    /**
     * Returns a cached empty ("") or missing value (".") instance. Nulls will return an empty value. Other
     * identifiers are returned as input.
     *
     * @param id An identifier string.
     * @return A cached "" or "." instance or the original input value
     */
    static String cacheId(String id) {
        return IdCache.cacheId(id);
    }

    static int calculateChangeLength(String ref, String alt) {
        VariantType.requireNonSymbolic(alt);
        return alt.length() - ref.length();
    }

    /**
     * Calculates the end position of the reference allele in the coordinate system provided.
     */
    static int calculateEnd(int start, CoordinateSystem coordinateSystem, String ref, String alt) {
        VariantType.requireNonSymbolic(alt);
        // Given the coordinate system (C) and a reference allele starting at start position (S) with Length (L) the end
        // position (E) is calculated as:
        //  C   S  L  E
        //  FC  1  1  1  (S + L - 1)  ('one-based')
        //  LO  0  1  1  (S + L)      ('zero-based')
        //  RO  1  1  2  (S + L)
        //  FO  0  1  2  (S + L + 1)
        return start + ref.length() + Coordinates.endDelta(coordinateSystem);
    }

}
