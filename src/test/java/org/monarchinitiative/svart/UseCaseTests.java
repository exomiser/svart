package org.monarchinitiative.svart;

import org.junit.jupiter.api.Test;
import org.monarchinitiative.svart.assembly.GenomicAssemblies;
import org.monarchinitiative.svart.assembly.GenomicAssembly;
import org.monarchinitiative.svart.sequence.*;
import org.monarchinitiative.svart.sequence.VariantTrimmer;
import org.monarchinitiative.svart.sequence.VariantTrimmer.VariantPosition;
import org.monarchinitiative.svart.vcf.VcfConverter;

import java.nio.file.Path;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.*;
import static org.junit.jupiter.api.Assertions.*;

class UseCaseTests {

    @Test
    void buildSimpleSnv() {
        GenomicVariant snv = GenomicVariant.of(TestContig.of(1, 1000), Strand.POSITIVE, Coordinates.oneBased(10, 10), "A", "T");
        assertThat(snv.start(), equalTo(10));
        assertThat(snv.ref(), equalTo("A"));
        assertThat(snv.alt(), equalTo("T"));
        assertThat(snv.length(), equalTo(1));
        assertThat(snv.changeLength(), equalTo(0));
    }

    @Test
    void buildSymbolicVariant() {
        GenomicVariant symbolicDel = GenomicVariant.of(TestContig.of(1, 1000), Strand.POSITIVE, Coordinates.oneBased(10, 100), "N", "<DEL>", -90);
        assertThat(symbolicDel.isSymbolic(), equalTo(true));
    }

    @Test
    void buildSymbolicBreakendVariant() {
        GenomicVariant breakend = GenomicVariant.of(TestContig.of(1, 1000), "bnd_U", Strand.POSITIVE, Coordinates.oneBased(101, 100), "N", "<BND>", 0);
        assertThat(breakend.isSymbolic(), equalTo(true));
        assertThat(breakend.isBreakend(), equalTo(true));

        GenomicVariant breakendFromStaticFactoryMethod = GenomicVariant.of(TestContig.of(1, 1000), "bnd_U", Strand.POSITIVE, Coordinates.oneBased(101, 100), "N", "<BND>", 0);
        assertEquals(breakend, breakendFromStaticFactoryMethod);
    }

    @Test
    void defineNewGenomicFeatureClassUsingComposition() {

        // Yep, a fully-fledged java class with all the benefits of implementing the GenomicInterval.
        record Exon(Contig contig, Strand strand, Coordinates coordinates, int exonNumber) implements GenomicInterval {
        }

        Exon exonOne = new Exon(TestContig.of(1, 1000), Strand.POSITIVE, Coordinates.oneBased(10, 200), 1);
        Exon exonTwo = new Exon(TestContig.of(1, 1000), Strand.POSITIVE, Coordinates.oneBased(300, 400), 2);
        // Exon cannot be transposed to the opposite strand as GenomicInterval doesn't implement Transposable. Neither
        // can the coordinate system be changed, because the GenomicInterval doesn't implement Convertible
        // won't compile
//        Exon onOtherStrand = exonOne.toOppositeStrand();
//        Exon zeroBasedExon = exonOne.toZeroBased();

        // but all the GenomicInterval-like behaviour is implemented by default.
        assertThat(exonOne.distanceTo(exonTwo), equalTo(99));
        assertThat(exonOne.overlaps(exonTwo), is(false));
        assertThat(exonOne.startOnStrandWithCoordinateSystem(Strand.NEGATIVE, CoordinateSystem.ZERO_BASED), equalTo(800));
        assertThat(exonOne.startWithCoordinateSystem(CoordinateSystem.ZERO_BASED), equalTo(exonOne.start() - 1));

        // Here we're making a more complicated class which is also Convertible and Transposable
        record TransposableFeature(Contig contig, Strand strand, Coordinates coordinates,  String id,
                                   String sequence) implements GenomicInterval, Convertible<TransposableFeature>, Transposable<TransposableFeature> {

            @Override
            public TransposableFeature withStrand(Strand other) {
                if (this.strand() == other) {
                    return this;
                }
                return new TransposableFeature(contig, other, coordinates.invert(contig), id, NucleotideSeq.reverseComplement(sequence));
            }

            @Override
            public TransposableFeature withCoordinateSystem(CoordinateSystem other) {
                if (this.coordinateSystem() == other) {
                    return this;
                }
                return new TransposableFeature(contig, strand, coordinates.withCoordinateSystem(other), id, sequence);
            }
        }

        // note that Exons and TransposableFeatures are still interoperable
        TransposableFeature featureOne = new TransposableFeature(exonOne.contig, exonOne.strand, exonOne.coordinates, "1", "ATGC");
        TransposableFeature featureOneTransposed = featureOne.toOppositeStrand();
        assertThat(featureOne.strand(), not(equalTo(featureOneTransposed.strand())));
        assertThat(featureOne, equalTo(featureOneTransposed.withStrand(featureOne.strand())));
        assertThat(featureOne.overlapLength(exonOne), equalTo(featureOne.length()));
    }

    @Test
    void implementingGenomicRegion() {

        interface SequenceFeature extends GenomicRegion {
            String id();
            String sequence();
        }

        /*
          This GenomicFeature implements the {@link GenomicRegion} interface. The API has been designed to work extremely
           nicely with Java records.
        */
        record GenomicFeature(Contig contig, Strand strand, Coordinates coordinates, String id, String sequence) implements SequenceFeature {

            @Override
            public GenomicFeature withCoordinateSystem(CoordinateSystem coordinateSystem) {
                // we do want to be able to change the coordinate system...
                if (this.coordinateSystem() == coordinateSystem) {
                    return this;
                }
                return new GenomicFeature(contig, strand, coordinates.withCoordinateSystem(coordinateSystem), id, sequence);
            }

            @Override
            public GenomicFeature withStrand(Strand other) {
                // ... but in this case we don't want to be able to change the strand
                // this is equivalent to a GenomicInterval extends Convertible<GenomicFeature>
                return this;
            }
        }

        /*
          This InheritanceBasedGenomicRegion extends the {@link BaseGenomicRegion} class
         */
        class InheritanceBasedGenomicRegion extends BaseGenomicRegion<InheritanceBasedGenomicRegion> implements SequenceFeature {

            private final String id;
            private final String sequence;

            protected InheritanceBasedGenomicRegion(Contig contig, Strand strand, Coordinates coordinates, String id, String sequence) {
                super(contig, strand, coordinates);
                this.id = id;
                this.sequence = sequence;
            }
            // notice here how there is no need to implement the withCoordinateSystem and withStrand methods as the base
            // class implements this by calling the newRegionInstance method. In this particular case it might be
            // advisable to override the withStrand method should the sequence also need to be reverse complemented.
            @Override
            protected InheritanceBasedGenomicRegion newRegionInstance(Contig contig, Strand strand, Coordinates coordinates) {
                return new InheritanceBasedGenomicRegion(contig, strand, coordinates, id, sequence);
            }

            @Override
            public String id() {
                return id;
            }

            @Override
            public String sequence() {
                return sequence;
            }
        }

        Contig contig = TestContig.of(1, 2000);
        Strand strand = Strand.POSITIVE;
        Coordinates coordinates = Coordinates.oneBased(100, 111);
        String id = "ID:123456";
        String sequence = "AAATTTGGGCCC";

        SequenceFeature compositionalSeqFeat = new GenomicFeature(contig, strand, coordinates, id, sequence);
        SequenceFeature inheritanceSeqFeat = new InheritanceBasedGenomicRegion(contig, strand, coordinates, id, sequence);
        // Once built, the API for each is identical.
        assertThat(compositionalSeqFeat.contig(), equalTo(inheritanceSeqFeat.contig()));
        assertThat(compositionalSeqFeat.strand(), equalTo(inheritanceSeqFeat.strand()));
        assertThat(compositionalSeqFeat.coordinates(), equalTo(inheritanceSeqFeat.coordinates()));
        assertThat(compositionalSeqFeat.id(), equalTo(inheritanceSeqFeat.id()));
        assertThat(compositionalSeqFeat.sequence(), equalTo(inheritanceSeqFeat.sequence()));
        assertThat(compositionalSeqFeat.overlapLength(inheritanceSeqFeat), equalTo(compositionalSeqFeat.length()));
    }

    @Test
    void measureDistances() {
        TestContig chr1 = TestContig.of(1, 1000);
        // homomorphic sites
        GenomicVariant ten = GenomicVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(10, 10), "A", "A");
        GenomicVariant eleven = GenomicVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(11, 11), "T", "T");
        GenomicVariant elevenZeroBased = GenomicVariant.of(chr1, Strand.POSITIVE, Coordinates.zeroBased(10, 11), "T", "T");
        GenomicVariant twelve = GenomicVariant.of(chr1, Strand.POSITIVE, Coordinates.oneBased(12, 12), "G", "G");

        // do they overlap?
        assertThat(ten.overlaps(ten), equalTo(true));
        assertThat(ten.overlaps(eleven), equalTo(false));
        assertThat(ten.overlaps(elevenZeroBased), equalTo(false));
        // doesn't matter if the regions are zero or one-based
        assertThat(eleven.overlaps(eleven), equalTo(true));
        assertThat(eleven.overlaps(elevenZeroBased), equalTo(true));

        // Measure the base interval distance between regions/variants
        //  10 | 11 | 12
        //  A  | T  | G
        assertThat(ten.distanceTo(ten), equalTo(0));
        // region 9-10 is adjacent to region 10-11 (zero bases between the intervals)
        assertThat(ten.distanceTo(eleven), equalTo(0));
        assertThat(ten.distanceTo(elevenZeroBased), equalTo(0));
        // region 9-10 has distance 1 to region 11-12 (one base between the intervals)
        assertThat(ten.distanceTo(twelve), equalTo(1));
        assertThat(twelve.distanceTo(ten), equalTo(-1));
    }

    @Test
    void createDonorAcceptorRegionFromExon() {
        TestContig contig = TestContig.of(1, 100);
        GenomicRegion exon = GenomicRegion.of(contig, Strand.POSITIVE, CoordinateSystem.zeroBased(), 50, 70);

        // DONOR
        GenomicRegion donor = GenomicRegion.of(exon.contig(), exon.strand(), exon.coordinateSystem(), exon.end() - 3, exon.end() + 6);
        assertThat(donor.overlaps(exon), equalTo(true));
        assertThat(donor.length(), equalTo(9));

        // ACCEPTOR
        GenomicRegion acceptor = GenomicRegion.of(exon.contig(), exon.strand(), exon.coordinateSystem(), exon.start() - 8 , exon.start() + 3);
        assertThat(acceptor.overlaps(exon), equalTo(true));
        assertThat(acceptor.length(), equalTo(11));
    }

    @Test
    void insertionLiesInExon() {
        TestContig contig = TestContig.of(1, 100);
        GenomicRegion exon = GenomicRegion.of(contig, Strand.POSITIVE, CoordinateSystem.oneBased(), 50, 70);

        GenomicVariant insertion = GenomicVariant.of(contig, "", Strand.POSITIVE, CoordinateSystem.oneBased(), 60, "A", "AC");
        assertThat(insertion.overlaps(exon), equalTo(true));
    }

    @Test
    void symbolicVariantContainsSnv() {
        Contig chr1 = TestContig.of(1, 1000);
        GenomicVariant largeIns = GenomicVariant.of(chr1, Strand.POSITIVE, CoordinateSystem.oneBased(), 1, 1, "T", "<INS>", 100);
        assertTrue(largeIns.contains(GenomicVariant.of(chr1, Strand.POSITIVE, CoordinateSystem.oneBased(), 1, "A", "T")));
        assertTrue(largeIns.contains(GenomicVariant.of(chr1, Strand.POSITIVE, CoordinateSystem.zeroBased(), 0, "A", "T")));
        assertFalse(largeIns.contains(GenomicVariant.of(chr1, Strand.POSITIVE, CoordinateSystem.oneBased(), 2, "C", "A")));
        assertTrue(largeIns.contains(GenomicBreakend.of(chr1, "bnd_A", Strand.POSITIVE, CoordinateSystem.oneBased(), 1, 0)));
    }

    @Test
    void checkGeneContainsVariant() {
        // Load the Human GRCh37.13 assembly from a NCBI assembly report
        GenomicAssembly b37 = GenomicAssembly.readAssembly(Path.of("src/test/resources/GCF_000001405.25_GRCh37.p13_assembly_report.txt"));
        // FGFR2 gene is located on chromosome 10 (CM000672.1): 123,237,848-123,357,972 reverse strand. (1-based, positive strand coordinates)
        Contig chr10b37 = b37.contigByName("10");
        // Create the negative strand coordinates for FGFR2 gene, from the positive stranded values using the invert method
        Coordinates negativeStrandFgfr2Coordinates = Coordinates.oneBased(123237848, 123357972).invert(chr10b37);
        // Coordinates{coordinateSystem=ONE_BASED, start=12176776, end=12296900}
        // Here we're modelling the gene using a GenomicInterval which cannot switch strands
        GenomicInterval fgfr2Gene = GenomicInterval.of(chr10b37, Strand.NEGATIVE, negativeStrandFgfr2Coordinates);
        // 10	123256215	.	T	G  - a pathogenic missense variant (GRCh37 VCF coordinates i.e. 1-based, positive strand)
        GenomicVariant snv = GenomicVariant.of(chr10b37, Strand.POSITIVE, CoordinateSystem.oneBased(), 123256215, "T", "G");
        //       123237848         123357972
        //       |     123256215   |
        // ------|-----X-----------|----> + strand chr10
        //       |------FGFR2------|
        // <-----|-----X-----------|----- - strand chr10
        //       |     12278533    |
        //       12296900          12176776
        // Because svart knows about coordinate systems and strands it is possible to...
        // keep the variant on the positive strand:
        assertThat(fgfr2Gene.contains(snv), equalTo(true));
        // or use it on the negative strand:
        // CompactSequenceVariant{contig=10, id='', strand=-, coordinateSystem=ONE_BASED, start=12278533, end=12278533, ref='A', alt='C', variantType=SNV, length=1, changeLength=0}
        assertThat(fgfr2Gene.contains(snv.toNegativeStrand()), equalTo(true));
    }

    @Test
    void emptyRegionsWithDifferentCoordinateSystems() {
        // these are empty regions and can be used to represent a 'slice' in-between two bases
        GenomicRegion oneBasedEmpty = GenomicRegion.of(Contig.unknown(), Strand.POSITIVE, CoordinateSystem.oneBased(), 1, 0);
        GenomicRegion zeroBasedEmpty = GenomicRegion.of(Contig.unknown(), Strand.POSITIVE, CoordinateSystem.zeroBased(), 0, 0);

        assertThat(oneBasedEmpty.contains(zeroBasedEmpty), equalTo(true));
        // convert coordinate systems using convenience methods
        assertThat(oneBasedEmpty.toZeroBased(), equalTo(zeroBasedEmpty));
        // convert coordinate systems using specific systems
        assertThat(oneBasedEmpty.withCoordinateSystem(CoordinateSystem.zeroBased()), equalTo(zeroBasedEmpty));
    }
    @Test
    void trimMultiAllelicSite() {
        // Given the VCF record:
        // chr1    225725424       .       CTT     C,CT    258.06  FreqFilter      AC=1,1;AF=0.500,0.500;AN=2;DP=7;ExcessHet=3.0103;FS=0.000;MAX_FREQ=3.1360424;MLEAC=1,1;MLEAF=0.500,0.500;MQ=60.00;QD=29.21;SOR=0.941    GT:AD:DP:GQ:PL  1/2:0,4,3:7:58:275,76,58,106,0,85
        Contig chr1 = TestContig.of(1, 249_250_621);
        VariantTrimmer leftShiftingTrimmer = VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.retainingCommonBase());

        GenomicVariant firstAllele = trim(leftShiftingTrimmer, chr1, "", Strand.POSITIVE, CoordinateSystem.oneBased(), 225_725_424, "CTT", "C");
        assertThat(firstAllele, equalTo(GenomicVariant.of(chr1, "", Strand.POSITIVE, CoordinateSystem.oneBased(), 225_725_424, "CTT", "C")));

        GenomicVariant secondAllele = trim(leftShiftingTrimmer, chr1, "", Strand.POSITIVE, CoordinateSystem.oneBased(), 225_725_424, "CTT", "CT");
        assertThat(secondAllele, equalTo(GenomicVariant.of(chr1, "", Strand.POSITIVE, CoordinateSystem.oneBased(), 225_725_424, "CT", "C")));
    }

    private GenomicVariant trim(VariantTrimmer variantTrimmer, Contig contig, String id, Strand strand, CoordinateSystem coordinateSystem, int start, String ref, String alt) {
        VariantPosition trimmed = variantTrimmer.trim(strand, start, ref, alt);
        return GenomicVariant.of(contig, id, strand, coordinateSystem, trimmed.start(), trimmed.ref(), trimmed.alt());
    }

    @Test
    void convertVcfRecord() {
        GenomicAssembly grCh37p13 = GenomicAssemblies.GRCh37p13();
        VcfConverter vcfConverter = new VcfConverter(grCh37p13, VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.retainingCommonBase()));
        // Given the VCF record:
        // chr1    225725424       .       CTT     C,CT    258.06  FreqFilter      AC=1,1;AF=0.500,0.500;AN=2;DP=7;ExcessHet=3.0103;FS=0.000;MAX_FREQ=3.1360424;MLEAC=1,1;MLEAF=0.500,0.500;MQ=60.00;QD=29.21;SOR=0.941    GT:AD:DP:GQ:PL  1/2:0,4,3:7:58:275,76,58,106,0,85
        Contig chr1 = grCh37p13.contigByName("1");

        GenomicVariant firstAllele = vcfConverter.convert(chr1, "",225_725_424, "CTT", "C");
        assertThat(firstAllele, equalTo(GenomicVariant.of(chr1, Strand.POSITIVE, CoordinateSystem.oneBased(), 225_725_424, "CTT", "C")));

        GenomicVariant secondAllele = vcfConverter.convert(chr1, "", 225_725_424, "CTT", "CT");
        assertThat(secondAllele, equalTo(GenomicVariant.of(chr1, Strand.POSITIVE, CoordinateSystem.oneBased(), 225_725_424, "CT", "C")));
    }

    @Test
    void parseGenomicRegionFromBedFile() {
        // Load the Human GRCh37.13 assembly from a NCBI assembly report
        GenomicAssembly b37 = GenomicAssembly.readAssembly(Path.of("src/test/resources/GCF_000001405.25_GRCh37.p13_assembly_report.txt"));
        // BED uses left-open coordinates, with positions in standard genomic coordinates (i.e. positive strand), with
        // the 6th column indicating the strand. Using the example from - https://grch37.ensembl.org/info/website/upload/bed.html
        GenomicRegion pos1 = parseBedRecord(b37, "chr7\t127471196\t127472363\tPos1\t0\t+");
        GenomicRegion neg1 = parseBedRecord(b37, "chr7\t127475864\t127477031\tNeg1\t0\t-");

        assertThat(pos1.contigName(), equalTo("7"));
        assertThat(pos1.startOnStrand(Strand.POSITIVE), equalTo(127471196));
        assertThat(pos1.endOnStrand(Strand.POSITIVE), equalTo(127472363));
        assertThat(pos1.startOnStrand(Strand.POSITIVE), equalTo(127471196));
        assertThat(pos1.strand(), equalTo(Strand.POSITIVE));

        assertThat(neg1.contigName(), equalTo("7"));
        // a new instance on the positive strand can be created using neg1.toPositiveStrand(), however this will create
        // a new object which may not be wanted in the long term, so to avoid this you can use the start/endOnStrand method
        // which will efficiently calculate the result of neg1.withStrand(POSITIVE).start()/.end()
        assertThat(neg1.startOnStrand(Strand.POSITIVE), equalTo(127475864));
        assertThat(neg1.endOnStrand(Strand.POSITIVE), equalTo(127477031));
        assertThat(neg1.strand(), equalTo(Strand.NEGATIVE));
    }

    private GenomicRegion parseBedRecord(GenomicAssembly genomicAssembly, String bedRecord) {
        String[] fields = bedRecord.split("\t");
        Contig contig = genomicAssembly.contigByName(fields[0]);
        Strand strand = Strand.parseStrand(fields[5]);
        int start = strand == Strand.POSITIVE ? Integer.parseInt(fields[1]) : Coordinates.invertCoordinate(CoordinateSystem.zeroBased(), contig, Integer.parseInt(fields[2]));
        int end = strand == Strand.POSITIVE ? Integer.parseInt(fields[2]) : Coordinates.invertCoordinate(CoordinateSystem.zeroBased(), contig, Integer.parseInt(fields[1]));
        return GenomicRegion.of(contig, strand, CoordinateSystem.zeroBased(), start, end);
    }

    @Test
    void breakendsAreNotLikeNonBreakends() {
        GenomicAssembly b37 = GenomicAssemblies.GRCh37p13();
        VcfConverter vcfConverter = new VcfConverter(b37, VariantTrimmer.leftShiftingTrimmer(VariantTrimmer.retainingCommonBase()));
        // VCF file, parsed with the HTSJDK to get a VariantContext instance...
        // CHR	POS	ID	REF	ALT
        // chr1	12345	rs123456	C	T	6	PASS	.
        GenomicVariant snv = vcfConverter.convert(vcfConverter.parseContig("chr1"), "rs123456", 12345, "CCC", "TCC");
        // chr1	12345	.	C	<INS>	6	PASS	SVTYPE=INS;END=12345;SVLEN=200
        GenomicVariant ins = vcfConverter.convertSymbolic(vcfConverter.parseContig("chr1"), "", 12345, 12345, "C", "<INS>", 200);
        // Breakends need special handling and cannot be converted using the convertSymbolic static method
        assertThrows(IllegalArgumentException.class, () -> vcfConverter.convertSymbolic(vcfConverter.parseContig("1"), "bnd_U", 12345, 12345, "C", "C[2:321682[", 0));
        // 1	12345	bnd_U	C	C[2:321682[	6	PASS	SVTYPE=BND;MATEID=bnd_V;EVENT=tra2
        // Breakends are a specialised breakend variant type, their strand is determined by the obtuse VCF square bracket notation. This one is on the positive strand.
        GenomicVariant bnd = vcfConverter.convertBreakend(vcfConverter.parseContig("1"), "bnd_U", 12345, "C", "C[2:321682[", "bnd_V", "tra2");
        assertInstanceOf(GenomicBreakendVariant.class, bnd);

        assertThat(snv.isSymbolic(), is(false));
        assertThat(snv.ref(), equalTo(ins.ref()));
        assertThat(snv.ref(), equalTo(bnd.ref()));
        assertThat(snv.overlaps(ins), is(true));
        // the breakend is a zero-length region on the positive strand between bases 12345 and 12346
        assertThat(snv.overlaps(bnd), is(false));
        assertThat(snv.distanceTo(bnd), equalTo(0));

        assertThat(ins.isSymbolic(), is(true));
        assertThat(ins.ref(), equalTo("C"));
        assertThat(ins.alt(), equalTo("<INS>"));
        assertThat(ins.overlaps(bnd), is(false));
        assertThat(ins.distanceTo(bnd), equalTo(0));

        assertThat(bnd.isSymbolic(), is(true));
        assertThat(bnd.isBreakend(), is(true));
        assertThat(bnd.ref(), equalTo("C"));
        assertThat(bnd.alt(), equalTo(""));
        assertThat(bnd.overlaps(bnd), is(true));
        assertThat(bnd.distanceTo(bnd), equalTo(0));
        // breakends cannot be flipped from one strand to the other
        assertSame(bnd, bnd.toOppositeStrand());
    }

    @Test
    void nonCanonicalBreakend_mantaUnresolved() {
        GenomicAssembly b37 = GenomicAssemblies.GRCh37p13();
        // 1	166448783	gnomAD-SV_v2.1_BND_1_4095	N	<BND>	892	UNRESOLVED	END=166448784;SVTYPE=BND;SVLEN=-1;CHR2=6;POS2=166448783;END2=166448784;ALGORITHMS=manta;EVIDENCE=PE;UNRESOLVED_TYPE=SINGLE_ENDER_+-;
        GenomicBreakend left = GenomicBreakend.of(b37.contigById(1), "", Strand.POSITIVE, CoordinateSystem.oneBased(), 166448784, 166448783);
        GenomicBreakend right = GenomicBreakend.unresolved(CoordinateSystem.oneBased());
        GenomicBreakendVariant bnd = GenomicBreakendVariant.of("gnomAD-SV_v2.1_BND_1_4095", left, right, "N", "");
        assertThat(bnd.ref(), equalTo("N"));
        assertThat(bnd.alt(), equalTo(""));
        assertThat(bnd.start(), equalTo(166448783));
        assertThat(bnd.end(), equalTo(166448783));
        assertThat(bnd.length(), equalTo(1));
        assertThat(bnd.changeLength(), equalTo(0));
    }

    @Test
    void nonCanonicalBreakend_snifflesTRA() {
        GenomicAssembly b37 = GenomicAssemblies.GRCh37p13();
        // https://github.com/fritzsedlazeck/Sniffles/issues/73  - should run with  "--report_BND true"
        // 1 	797316 	TRA0029399SUR 	N 	<TRA> 	. 	PASS 	SUPP=2;AVGLEN=100000;med_start=797265;med_stop=797265;SVTYPE=TRA;SVMETHOD=SURVIVORv2;CHR2=8;END=245650;STRANDS=++;
        GenomicBreakend left = GenomicBreakend.of(b37.contigById(1), "", Strand.POSITIVE, Coordinates.of(CoordinateSystem.oneBased(), 797317, 797316));
        // CHR2=8;END=245650;STRANDS=++;
        GenomicBreakend right = GenomicBreakend.of(b37.contigById(8), "", Strand.POSITIVE, Coordinates.of(CoordinateSystem.oneBased(), 245651, 245650));
        GenomicBreakendVariant bnd = GenomicBreakendVariant.of("TRA0029399SUR", left, right, "N", "");
        assertThat(bnd.ref(), equalTo("N"));
        assertThat(bnd.alt(), equalTo(""));
        assertThat(bnd.start(), equalTo(797316));
        assertThat(bnd.end(), equalTo(797316));
        assertThat(bnd.length(), equalTo(1));
        assertThat(bnd.changeLength(), equalTo(0));
    }
}
