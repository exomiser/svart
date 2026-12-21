package org.monarchinitiative.svart.vcf;

import org.monarchinitiative.svart.*;
import org.monarchinitiative.svart.assembly.GenomicAssembly;
import org.monarchinitiative.svart.sequence.NucleotideSeq;

import java.util.Objects;

/**
 * This class resolves a {@link GenomicBreakendVariant} from primitive VCF inputs based on the VCF 4.2 specifications:
 * <p>
 * 5.4 Specifying complex rearrangements with breakends
 * <p>
 * An arbitrary rearrangement event can be summarized as a set of novel adjacencies. Each adjacency ties together
 * 2 breakends. The two breakends at either end of a novel adjacency are called mates.
 * There is one line of VCF (i.e. one record) for each of the two breakends in a novel adjacency. A breakend record is
 * identified with the tag “SVTYPE=BND” in the INFO field. The REF field of a breakend record indicates a base or
 * sequence s of bases beginning at position POS, as in all VCF records. The ALT field of a breakend record indicates
 * a replacement for s. This “breakend replacement” has three parts:
 * <p>
 * 1. The string t that replaces places s. The string t may be an extended version of s if some novel bases are inserted
 * during the formation of the novel adjacency.
 * <p>
 * 2. The position p of the mate breakend, indicated by a string of the form “chr:pos”. This is the location of the
 * first mapped base in the piece being joined at this novel adjacency.
 * <p>
 * 3. The direction that the joined sequence continues in, starting from p. This is indicated by the orientation of
 * square brackets surrounding p.
 * <p>
 * These 3 elements are combined in 4 possible ways to create the ALT. In each of the 4 cases, the assertion is that s
 * is replaced with t, and then some piece starting at position p is joined to t. The cases are:
 * <p>
 * <pre>
 *  REF  ALT     Meaning
 *  s    t[p[    piece extending to the right of p is joined after t
 *  s    t]p]    reverse comp piece extending left of p is joined after t
 *  s    ]p]t    piece extending to the left of p is joined before t
 *  s    [p[t    reverse comp piece extending right of p is joined before t
 * </pre>
 * The example in Figure 1 shows a 3-break operation involving 6 breakends. It exemplifies all possible orientations
 * of breakends in adjacencies. Notice how the ALT field expresses the orientation of the breakends.
 * <p>
 * <pre>
 * #CHROM  POS     ID      REF   ALT            QUAL FILTER  INFO
 * 2       321681  bnd_W   G     G]17:198982]   6    PASS    SVTYPE=BND;MATEID=bnd_Y;EVENTID=2
 * 2       321682  bnd_V   T     ]13:123456]T   6    PASS    SVTYPE=BND;MATEID=bnd_U;EVENTID=1
 * 13      123456  bnd_U   C     C[2:321682[    6    PASS    SVTYPE=BND;MATEID=bnd_V;EVENTID=1
 * 13      123457  bnd_X   A     [17:198983[A   6    PASS    SVTYPE=BND;MATEID=bnd_Z;EVENTID=3
 * 17      198982  bnd_Y   A     A]2:321681]    6    PASS    SVTYPE=BND;MATEID=bnd_W;EVENTID=2
 * 17      198983  bnd_Z   C     [13:123457[C   6    PASS    SVTYPE=BND;MATEID=bnd_X;EVENTID=3
 * </pre>
 *
 * @author Jules Jacobsen <j.jacobsen@qmul.ac.uk>
 * @author Daniel Danis <daniel.danis@jax.org>
 */
public final class VcfBreakendResolver {

    private static final CoordinateSystem VCF_COORDINATE_SYSTEM = CoordinateSystem.ONE_BASED;
    private static final Strand VCF_STRAND = Strand.POSITIVE;

    private final GenomicAssembly genomicAssembly;

    public VcfBreakendResolver(GenomicAssembly genomicAssembly) {
        this.genomicAssembly = genomicAssembly;
    }

    public GenomicBreakendVariant resolve(String eventId, String id, String mateId, Contig contig, int position, String ref, String alt) {
        return resolve(eventId, id, mateId, contig, position, ConfidenceInterval.precise(), ConfidenceInterval.precise(), ref, alt);
    }

    /**
     * Reads the ALT into the terms of this table and translates them into a
     * {@link GenomicBreakendVariant}. Each breakend is on the strand where its sequence is read towards the break, so
     * that reading along the left breakend and then along the right breakend follows the novel adjacency:
     * <pre>
     *  ALT     the piece is joined   left breakend              the piece extends   right breakend
     *  t[p[    after t               POSITIVE, break after s    right of p          POSITIVE, break before p
     *  t]p]    after t               POSITIVE, break after s    left of p           NEGATIVE, break after p
     *  ]p]t    before t              NEGATIVE, break before s   left of p           NEGATIVE, break after p
     *  [p[t    before t              NEGATIVE, break before s   right of p          POSITIVE, break before p
     * </pre>
     * The REF and ALT of the {@link GenomicBreakendVariant} are s and the inserted bases of t, on the strand of the left
     * breakend.
     */
    public GenomicBreakendVariant resolve(String eventId, String id, String mateId, Contig contig, int position, ConfidenceInterval ciPos, ConfidenceInterval ciEnd, String ref, String alt) {
        if (!VariantType.isBreakend(alt)) {
            throw new IllegalArgumentException("Unable to resolve non-breakend variant!");
        }
        if (ref.length() != 1) {
            throw new IllegalArgumentException("Invalid breakend! Ref allele '" + ref + "' must be single base");
        }
        BreakendAlt breakendAlt = BreakendAlt.parse(contig, position, ref, alt);

        GenomicBreakend left = switch (breakendAlt.joined()) {
            case AFTER_T -> breakend(contig, id, Strand.POSITIVE, breakAfter(position), ciPos);
            case BEFORE_T -> breakend(contig, id, Strand.NEGATIVE, breakBefore(position), ciPos);
        };
        GenomicBreakend right = switch (breakendAlt) {
            case BreakendAlt.Mated mated -> switch (mated.extending()) {
                case RIGHT_OF_P -> breakend(mateContig(mated), mateId, Strand.POSITIVE, breakBefore(mated.p()), ciEnd);
                case LEFT_OF_P -> breakend(mateContig(mated), mateId, Strand.NEGATIVE, breakAfter(mated.p()), ciEnd);
            };
            case BreakendAlt.Single single -> GenomicBreakend.unresolved(VCF_COORDINATE_SYSTEM, mateId);
        };
        return GenomicBreakendVariant.of(eventId, left, right, onStrand(left.strand(), ref), onStrand(left.strand(), breakendAlt.inserted()));
    }

    // A break is an empty region between two bases. In VCF coordinates the empty region starting at a position lies
    // before the base at that position.
    private static int breakBefore(int position) {
        return position;
    }

    private static int breakAfter(int position) {
        return position + 1;
    }

    private static GenomicBreakend breakend(Contig contig, String id, Strand strand, int breakPosition, ConfidenceInterval confidenceInterval) {
        // VCF coordinates are always given in 1-based coordinates on the POS strand, so we need to check the position
        // and *then* create the breakend on the strand indicated - do not be tempted to inline the strand part prematurely!
        Coordinates coordinates = Coordinates.ofBreakend(VCF_COORDINATE_SYSTEM, breakPosition, confidenceInterval);
        return GenomicBreakend.of(contig, id, strand, strand == VCF_STRAND ? coordinates : coordinates.invert(contig));
    }

    private Contig mateContig(BreakendAlt.Mated mated) {
        Contig mateContig = genomicAssembly.contigByName(mated.mateContig());
        if (mateContig.equals(Contig.unknown())) {
            throw new IllegalArgumentException("Unknown mate contig `" + mated.mateContig() + '`');
        }
        return mateContig;
    }

    private static String onStrand(Strand strand, String vcfSequence) {
        return strand == VCF_STRAND ? vcfSequence : NucleotideSeq.reverseComplement(vcfSequence);
    }

    public Contig parseMateContig(String alt) {
        return genomicAssembly.contigByName(BreakendAlt.mateContig(alt));
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        VcfBreakendResolver that = (VcfBreakendResolver) o;
        return genomicAssembly.equals(that.genomicAssembly);
    }

    @Override
    public int hashCode() {
        return Objects.hash(genomicAssembly);
    }

    @Override
    public String toString() {
        return "VcfBreakendResolver{" +
                "genomicAssembly=" + genomicAssembly.name() +
                '}';
    }
}
