package org.monarchinitiative.svart.vcf;

import org.monarchinitiative.svart.Contig;
import org.monarchinitiative.svart.CoordinateSystem;
import org.monarchinitiative.svart.GenomicBreakend;
import org.monarchinitiative.svart.GenomicBreakendVariant;
import org.monarchinitiative.svart.Strand;
import org.monarchinitiative.svart.sequence.NucleotideSeq;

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
        ref = refOrUnknownBase(ref);
        if (right.isUnresolved()) {
            return left.strand() == Strand.POSITIVE ? ref + ins + '.' : '.' + ins + ref;
        }
        // there is no base at the virtual telomeric positions 0 and length + 1, so VCF uses a '.' in its place
        String base = isTelomericPosition(left.contig(), vcfPos(left)) ? "." : ref;
        return left.strand() == Strand.POSITIVE ? base + ins + mateString(right) : mateString(right) + ins + base;
    }

    private static int vcfPos(GenomicBreakend left) {
        int start = left.startOnStrandWithCoordinateSystem(Strand.POSITIVE, CoordinateSystem.ONE_BASED);
        // the ref base is before the break on the POSITIVE strand and after it on the NEGATIVE strand
        return left.strand().isPositive() ? start - 1 : start;
    }

    /**
     * @return true if the VCF position is one of the virtual telomeric positions 0 or length + 1 of the contig
     */
    static boolean isTelomericPosition(Contig contig, int pos) {
        return pos == 0 || pos == contig.length() + 1;
    }

    /**
     * Builds the mate breakend string e.g. '[6:12345[' for the POSITIVE strand or ']6:12345]' for the NEGATIVE strand
     */
    private static String mateString(GenomicBreakend right) {
        int start = right.startOnStrandWithCoordinateSystem(Strand.POSITIVE, CoordinateSystem.ONE_BASED);
        // the mate base is after the break on the POSITIVE strand and before it on the NEGATIVE strand
        int pos = right.strand().isPositive() ? start : start - 1;
        char mateEndStrand = right.strand() == Strand.POSITIVE ? '[' : ']';
        return mateEndStrand + right.contigName() + ':' + pos + mateEndStrand;
    }
}
