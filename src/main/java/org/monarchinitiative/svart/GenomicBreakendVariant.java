package org.monarchinitiative.svart;

import org.monarchinitiative.svart.vcf.VcfBreakendFormatter;
import org.monarchinitiative.svart.vcf.VcfBreakendResolver;

import java.util.Objects;

/**
 * A {@link GenomicBreakendVariant} is a specialised type of {@link GenomicVariant} for representing pairs of
 * {@link GenomicBreakend}. The VCF specification uses a specialised notation within the ALT allele to represent the
 * orientation and strand of the breakend pairs, with MATEID and EVENTID INFO fields to assist grouping ends with their
 * mates into an 'event', for example:
 * <pre>
 * #CHROM  POS     ID      REF   ALT            QUAL FILTER  INFO
 * 2       321682  bnd_V   T     ]13:123456]T   6    PASS    SVTYPE=BND;MATEID=bnd_U;EVENTID=1
 * 13      123456  bnd_U   C     C[2:321682[    6    PASS    SVTYPE=BND;MATEID=bnd_V;EVENTID=1
 * </pre>
 * Here each record is 'resolved' into a {@link GenomicBreakendVariant} using
 * {@link org.monarchinitiative.svart.vcf.VcfConverter#convertBreakend} or a {@link VcfBreakendResolver}. This is the only
 * representation of a breakend ALT allele, as a {@link GenomicSymbolicVariant} cannot be created from one.
 * <p>
 * The resulting strands, positions and sequences can differ significantly from the VCF representation, as the REF and
 * ALT alleles represent the actual sequence changes on the strand of the left breakend. In order to return back to VCF
 * convention, the {@link VcfBreakendFormatter} can be used to re-construct the POS, REF and ALT values.
 * <p>
 * The {@link #mateId()} is the id of the right breakend. The full re-arrangement can be assembled by matching the
 * {@link #mateId()} of one {@link GenomicBreakendVariant} with the {@link #id()} of another.
 * <p>
 *
 * @author Jules Jacobsen <j.jacobsen@qmul.ac.uk>
 */
public record GenomicBreakendVariant(String eventId, GenomicBreakend left, GenomicBreakend right, String ref, String alt) implements GenomicVariant {

    public GenomicBreakendVariant {
        Objects.requireNonNull(eventId, "Event ID must not be null");
        Objects.requireNonNull(left, "Left breakend cannot be null");
        Objects.requireNonNull(right, "Right breakend cannot be null");
        Objects.requireNonNull(ref, "Ref sequence cannot be null");
        Objects.requireNonNull(alt, "Alt sequence cannot be null");

        //check alt is either empty or contains [ATGC]+ / IUPAC bases in VcfBreakendResolver
        if (left.coordinateSystem() != right.coordinateSystem()) {
            throw new IllegalStateException("Breakend variant left and right breakends must have same coordinate system!");
        }
        if (left.isUnresolved()) {
            throw new IllegalArgumentException("Left breakend cannot be unresolved.");
        }
    }

    @Override
    public Contig contig() {
        return left.contig();
    }

    @Override
    public Coordinates coordinates() {
        return left.coordinates();
    }

    @Override
    public String id() {
        return left.id();
    }

    @Override
    public int start() {
        return left.start() - ref.length();
    }

    @Override
    public int end() {
        return left.end();
    }

    @Override
    public Strand strand() {
        return left.strand();
    }


    public String mateId() {
        return right().id();
    }

    /**
     * This method returns the unchanged breakend variant, since <em>left</em> and <em>right</em> breakend might be
     * located on different strands, and it may not be possible to convert the breakend variant to required
     * <code>strand</code>.
     * <p>
     * For instance, the VCF record
     * <pre>2	321681	bnd_W	G	G]17:198982]	6	PASS	SVTYPE=BND;MATEID=bnd_Y;EVENT=tra1</pre>
     * describes a breakend <em>bnd_W</em> that is located at <em>2:321,681</em> on {@link Strand#POSITIVE}, and
     * the mate breakend <em>bnd_Y</em> located at <em>17:83,058,460</em> on {@link Strand#NEGATIVE}.
     * <p>
     * This variant cannot be converted to {@link Strand#NEGATIVE}, the {@link #left()} breakend will always be on
     * {@link Strand#POSITIVE}.
     * <p>
     * Note: {@link #toOppositeStrand()} also returns this variant with no change.
     * @param other target strand
     * @return this variant with <em>no change</em>
     */
    @Override
    public GenomicBreakendVariant withStrand(Strand other) {
        return this;
    }

    @Override
    public GenomicBreakendVariant toOppositeStrand() {
        return this;
    }

    /**
     * @return the coordinateSystem of the Left side.
     */
    @Override
    public CoordinateSystem coordinateSystem() {
        return left.coordinateSystem();
    }

    @Override
    public GenomicBreakendVariant withCoordinateSystem(CoordinateSystem coordinateSystem) {
        if (left.coordinateSystem() == coordinateSystem) {
            return this;
        }
        GenomicBreakend leftAltered = left.withCoordinateSystem(coordinateSystem);
        GenomicBreakend rightAltered = right.withCoordinateSystem(coordinateSystem);
        return new GenomicBreakendVariant(eventId, leftAltered, rightAltered, ref, alt);
    }

    @Override
    public int length() {
        return Coordinates.length(coordinateSystem(), start(), end());
    }

    /**
     * @return length of the sequence inserted between breakends
     */
    @Override
    public int changeLength() {
        return alt.length();
    }

    @Override
    public GenomicBreakendVariant toZeroBased() {
        return withCoordinateSystem(CoordinateSystem.ZERO_BASED);
    }

    @Override
    public GenomicBreakendVariant toOneBased() {
        return withCoordinateSystem(CoordinateSystem.ONE_BASED);
    }

    @Override
    public VariantType variantType() {
        return VariantType.BND;
    }

    @Override
    public boolean isSymbolic() {
        return true;
    }

    @Override
    public boolean isBreakend() {
        return true;
    }

    /**
     * A {@link GenomicBreakendVariant} of the given values. When converting from VCF it is recommended to use
     * {@link org.monarchinitiative.svart.vcf.VcfConverter#convertBreakend} or a {@link VcfBreakendResolver}, as the REF
     * and ALT alleles required here represent the actual sequence changes on the strand of the left breakend and not
     * the values from the VCF file. In order to return back to VCF convention, the {@link VcfBreakendFormatter} can be
     * used to re-construct the REF and ALT alleles.
     *
     * @param eventId The VCF event ID
     * @param left  The left {@link GenomicBreakend}
     * @param right The right {@link GenomicBreakend}
     * @param ref The REF allele <b>AS IT WOULD BE REPRESENTED ON THE LEFT BREAKEND STRAND</b>
     * @param alt Any inserted bases <b>AS IT WOULD BE REPRESENTED ON THE LEFT BREAKEND STRAND</b> if any, or empty.
     * @return a {@link GenomicBreakendVariant} composed of the input values.
     */
    public static GenomicBreakendVariant of(String eventId, GenomicBreakend left, GenomicBreakend right, String ref, String alt) {
        return new GenomicBreakendVariant(eventId, left, right, ref, alt);
    }

}
