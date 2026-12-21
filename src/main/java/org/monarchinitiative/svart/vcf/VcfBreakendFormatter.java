package org.monarchinitiative.svart.vcf;

import org.monarchinitiative.svart.CoordinateSystem;
import org.monarchinitiative.svart.GenomicBreakend;
import org.monarchinitiative.svart.GenomicBreakendVariant;
import org.monarchinitiative.svart.Strand;
import org.monarchinitiative.svart.sequence.NucleotideSeq;
import org.monarchinitiative.svart.vcf.BreakendAlt.Extending;
import org.monarchinitiative.svart.vcf.BreakendAlt.Joined;

/**
 * Utility class for converting {@link GenomicBreakendVariant} back into their VCF representation.
 *
 * @author Jules Jacobsen <j.jacobsen@qmul.ac.uk>
 * @author Daniel Danis <daniel.danis@jax.org>
 */
public final class VcfBreakendFormatter {

    private VcfBreakendFormatter() {
        // static utility class
    }

    /**
     * Create VCF <em>pos</em> value for the <code>variant</code>.
     *
     * @param variant breakend variant
     * @return int POS value for use in VCF files
     */
    public static int makePosVcfField(GenomicBreakendVariant variant) {
        return vcfPos(variant.left());
    }

    /**
     * Create <em>ref</em> allele representation for the <code>variant</code>. VCF requires a ref base for a breakend,
     * so an 'N' is returned if the <code>variant</code> has an empty ref allele.
     *
     * @param variant breakend variant
     * @return string with breakend <em>ref</em> allele representation in VCF format
     */
    public static String makeRefVcfField(GenomicBreakendVariant variant) {
        return refOrUnknownBase(toPositiveStrand(variant.strand(), variant.ref()));
    }

    private static String refOrUnknownBase(String ref) {
        return ref.isEmpty() ? "N" : ref;
    }

    /**
     * Create <em>alt</em> allele representation for the <code>variant</code>.
     *
     * @param variant breakend variant
     * @return string with breakend <em>alt</em> allele representation in VCF format
     */
    public static String makeAltVcfField(GenomicBreakendVariant variant) {
        String alt = toPositiveStrand(variant.strand(), variant.alt());
        String ref = toPositiveStrand(variant.strand(), variant.ref());
        return makeAltVcfField(variant.left(), variant.right(), ref, alt);
    }

    private static String toPositiveStrand(Strand strand, String allele) {
        return strand.isPositive() ? allele : NucleotideSeq.reverseComplement(allele);
    }

    /**
     * Create <em>alt</em> allele representation.
     *
     * @param left  left breakend
     * @param right right breakend
     * @param ref   string with <em>ref</em> allele on {@link Strand#POSITIVE}. If empty, an 'N' will be used in its place.
     * @param ins   string with <em>inserted</em> sequence on {@link Strand#POSITIVE}
     * @return string with breakend <em>alt</em> allele representation in VCF format
     */
    public static String makeAltVcfField(GenomicBreakend left, GenomicBreakend right, String ref, String ins) {
        BreakendAlt breakendAlt = breakendAlt(left, right, ins);
        return breakendAlt.format(left.contig(), vcfPos(left), refOrUnknownBase(ref));
    }

    // The reverse of VcfBreakendResolver.resolve - see the table there.
    private static BreakendAlt breakendAlt(GenomicBreakend left, GenomicBreakend right, String ins) {
        Joined joined = switch (left.strand()) {
            case POSITIVE -> Joined.AFTER_T;
            case NEGATIVE -> Joined.BEFORE_T;
        };
        if (right.isUnresolved()) {
            return new BreakendAlt.Single(joined, ins);
        }
        return switch (right.strand()) {
            case POSITIVE -> new BreakendAlt.Mated(joined, ins, right.contigName(), baseAfter(vcfBreakPos(right)), Extending.RIGHT_OF_P);
            case NEGATIVE -> new BreakendAlt.Mated(joined, ins, right.contigName(), baseBefore(vcfBreakPos(right)), Extending.LEFT_OF_P);
        };
    }

    private static int vcfPos(GenomicBreakend left) {
        return switch (left.strand()) {
            case POSITIVE -> baseBefore(vcfBreakPos(left));
            case NEGATIVE -> baseAfter(vcfBreakPos(left));
        };
    }

    private static int vcfBreakPos(GenomicBreakend breakend) {
        return breakend.startOnStrandWithCoordinateSystem(Strand.POSITIVE, CoordinateSystem.ONE_BASED);
    }

    // A break is an empty region between two bases. In VCF coordinates the empty region starting at a position lies
    // before the base at that position.
    private static int baseBefore(int breakPosition) {
        return breakPosition - 1;
    }

    private static int baseAfter(int breakPosition) {
        return breakPosition;
    }
}
