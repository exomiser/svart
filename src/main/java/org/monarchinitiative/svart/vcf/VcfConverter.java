package org.monarchinitiative.svart.vcf;

import org.monarchinitiative.svart.*;
import org.monarchinitiative.svart.assembly.GenomicAssembly;
import org.monarchinitiative.svart.ConfidenceInterval;
import org.monarchinitiative.svart.sequence.VariantTrimmer;
import org.monarchinitiative.svart.sequence.VariantTrimmer.VariantPosition;

import java.util.Objects;

/**
 * Utility class for converting VCF variants into {@link GenomicVariant} objects. This class assumes VCF input coordinates with
 * the positions being provided as FULLY_CLOSED (one-based) on the POSITIVE strand. The class will trim any non-symbolic/breakend
 * alleles.
 */
public final class VcfConverter {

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
     * Multi-allelic (e.g. CTT,CCT) or breakend (e.g. {@literal C[2:12345[}) ALT alleles are not supported and will
     * throw an {@link IllegalArgumentException}. Use a {@linkplain #convertBreakend} method for breakend alleles.
     *
     * @throws IllegalArgumentException when supplied with a multi-allelic or breakend alt allele
     */
    public GenomicVariant convertSymbolic(Contig contig, String id, int pos, int end, String ref, String alt, int svlen) {
        if (VariantType.isBreakend(alt)) {
            throw new IllegalArgumentException("Cannot convert breakend to a symbolic variant: '" + contig.name() + "-" + pos + "-" + ref + "-" + alt + "'");
        }
        VariantType.requireSymbolic(alt);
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
     * Multi-allelic (e.g. CTT,CCT) or breakend (e.g. {@literal C[2:12345[}) ALT alleles are not supported and will
     * throw an {@link IllegalArgumentException}. Use a {@linkplain #convertBreakend} method for breakend alleles.
     *
     * @throws IllegalArgumentException when supplied with a multi-allelic or breakend alt allele
     */
    public GenomicSymbolicVariant convertSymbolic(Contig contig, String id, int start, ConfidenceInterval startCi, int end, ConfidenceInterval endCi, String ref, String alt, int svlen) {
        if (VariantType.isBreakend(alt)) {
            throw new IllegalArgumentException("Cannot convert breakend to a symbolic variant: '" + contig.name() + "-" + start + "-" + ref + "-" + alt + "'");
        }
        VariantType.requireSymbolic(alt);
        VariantPosition trimmed = variantTrimmer.trim(Strand.POSITIVE, start, ref, alt);
        Coordinates coordinates = Coordinates.of(CoordinateSystem.ONE_BASED, trimmed.start(), startCi, end, endCi);
        return GenomicSymbolicVariant.of(contig, id, Strand.POSITIVE, coordinates, trimmed.ref(), trimmed.alt(), svlen);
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
