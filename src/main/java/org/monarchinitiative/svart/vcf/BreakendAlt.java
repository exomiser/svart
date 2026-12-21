package org.monarchinitiative.svart.vcf;

import org.monarchinitiative.svart.Contig;

import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * The ALT of a VCF breakend record, read as it is written in section 5.4 of the VCF specification. The REF is a base
 * <em>s</em> at POS and the ALT has one of these six forms, where <em>t</em> is the sequence which replaces s and
 * <em>p</em> is the position of the mate:
 * <pre>
 *  REF  ALT     Meaning                                                      joined    extending
 *  s    t[p[    piece extending to the right of p is joined after t          AFTER_T   RIGHT_OF_P
 *  s    t]p]    reverse comp piece extending left of p is joined after t     AFTER_T   LEFT_OF_P
 *  s    ]p]t    piece extending to the left of p is joined before t          BEFORE_T  LEFT_OF_P
 *  s    [p[t    reverse comp piece extending right of p is joined before t   BEFORE_T  RIGHT_OF_P
 *  s    t.      single breakend, an unknown piece is joined after t          AFTER_T
 *  s    .t      single breakend, an unknown piece is joined before t         BEFORE_T
 * </pre>
 * There is no base at the virtual telomeric positions 0 and length + 1 of a contig, so in a mated breakend at one of
 * these positions the s of t is written as a '.', for example {@code .[13:123457[}. The specification only shows this
 * for a t with no inserted bases, but this class will also read and write a t with them, for example
 * {@code .ACG[13:123457[} or {@code ]13:123457]ACG.}, where the '.' is in the place of s.
 * <p>
 * This is only what the ALT says. Nothing here knows about a strand or a coordinate, as these are decided by the
 * {@link VcfBreakendResolver}.
 */
sealed interface BreakendAlt {

    /**
     * The side of t on which the mate piece is joined.
     */
    enum Joined {AFTER_T, BEFORE_T}

    /**
     * The direction in which the mate piece extends from p.
     */
    enum Extending {
        RIGHT_OF_P('['),
        LEFT_OF_P(']');

        private final char bracket;

        Extending(char bracket) {
            this.bracket = bracket;
        }

        /**
         * @return the bracket written on both sides of p, so {@code [p[} or {@code ]p]}
         */
        char bracket() {
            return bracket;
        }

        static Extending ofBrackets(char open, char close, String alt) {
            for (Extending extending : values()) {
                if (extending.bracket == open && extending.bracket == close) {
                    return extending;
                }
            }
            throw new IllegalArgumentException("Invalid bracket orientation in `" + alt + '`');
        }
    }

    Joined joined();

    /**
     * @return the bases of t which are not s. These are the bases inserted between s and the mate piece, if any.
     */
    String inserted();

    record Mated(Joined joined, String inserted, String mateContig, int p, Extending extending) implements BreakendAlt {
    }

    record Single(Joined joined, String inserted) implements BreakendAlt {
    }

    String BASES = "[ACGTUWSMKRYBDHVNacgtuwsmkrybdhvn]";

    // t[p[  t]p]  ]p]t  [p[t   where the s of t can be a '.' at a telomere
    Pattern MATED = Pattern.compile("^(?<before>\\.?B*)(?<open>[\\[\\]])(?<contig>[\\w._<>]+):(?<p>\\d+)(?<close>[\\[\\]])(?<after>B*\\.?)$".replace("B", BASES));

    // t.  .t
    Pattern SINGLE = Pattern.compile("^(?:(?<before>B+)\\.|\\.(?<after>B+))$".replace("B", BASES));

    /**
     * @param contig the contig of the record
     * @param pos    the POS of the record
     * @param ref      the REF of the record
     * @param alt    the ALT of the record
     * @throws IllegalArgumentException if the ALT is not one of the six forms, or if t does not contain s
     */
    static BreakendAlt parse(Contig contig, int pos, String ref, String alt) {
        Matcher mated = MATED.matcher(alt);
        if (mated.matches()) {
            String before = mated.group("before");
            String after = mated.group("after");
            if (!before.isEmpty() && !after.isEmpty()) {
                throw new IllegalArgumentException("Sequence present both at the beginning (`" + before + "`) and the end (`" + after + "`) of alt field");
            }
            Joined joined = after.isEmpty() ? Joined.AFTER_T : Joined.BEFORE_T;
            String t = joined == Joined.AFTER_T ? before : after;
            if (t.contains(".")) {
                // there is no base at the virtual telomeric positions 0 and length + 1, so VCF writes s as a '.'
                requireTelomericPosition(contig, pos, alt);
                t = t.replace(".", ref);
            }
            Extending extending = Extending.ofBrackets(mated.group("open").charAt(0), mated.group("close").charAt(0), alt);
            return new Mated(joined, inserted(joined, t, ref, alt), mated.group("contig"), Integer.parseInt(mated.group("p")), extending);
        }
        Matcher single = SINGLE.matcher(alt);
        if (single.matches()) {
            Joined joined = single.group("before") != null ? Joined.AFTER_T : Joined.BEFORE_T;
            String t = single.group(joined == Joined.AFTER_T ? "before" : "after");
            return new Single(joined, inserted(joined, t, ref, alt));
        }
        throw new IllegalArgumentException("Invalid breakend alt record " + alt);
    }

    /**
     * Writes the ALT. This is the reverse of {@link #parse}.
     *
     * @param contig the contig of the record
     * @param pos    the POS of the record
     * @param s      the REF of the record
     * @return the ALT of the record
     */
    default String format(Contig contig, int pos, String s) {
        String mate = switch (this) {
            case Mated mated -> mated.extending().bracket() + mated.mateContig() + ':' + mated.p() + mated.extending().bracket();
            case Single single -> ".";
        };
        // there is no base at the virtual telomeric positions 0 and length + 1, so VCF writes s as a '.'
        String base = this instanceof Mated && isTelomericPosition(contig, pos) ? "." : s;
        return switch (joined()) {
            case AFTER_T -> base + inserted() + mate;
            case BEFORE_T -> mate + inserted() + base;
        };
    }

    /**
     * @return the contig name of the mate, or an empty string if the ALT is not a mated breakend
     */
    static String mateContig(String alt) {
        Matcher mated = MATED.matcher(alt);
        return mated.matches() ? mated.group("contig") : "";
    }

    /**
     * t is s with any inserted bases on the side where the mate piece is joined, so it is {@code s + inserted} when
     * the piece is joined after t and {@code inserted + s} when it is joined before t.
     */
    private static String inserted(Joined joined, String t, String s, String alt) {
        return switch (joined) {
            case AFTER_T -> {
                requireMatchingRef(t.startsWith(s), s, alt);
                yield t.substring(s.length());
            }
            case BEFORE_T -> {
                requireMatchingRef(t.endsWith(s), s, alt);
                yield t.substring(0, t.length() - s.length());
            }
        };
    }

    private static void requireMatchingRef(boolean matches, String s, String alt) {
        if (!matches) {
            throw new IllegalArgumentException("Invalid breakend alt `" + alt + "`. No matching ref allele `" + s + "` at beginning or end of alt sequence");
        }
    }

    private static void requireTelomericPosition(Contig contig, int pos, String alt) {
        if (!isTelomericPosition(contig, pos)) {
            throw new IllegalArgumentException("Invalid breakend alt `" + alt + "`. A '.' can only replace the ref base at the telomeric positions 0 or " + (contig.length() + 1) + " of contig " + contig.name() + " but position was " + pos);
        }
    }

    /**
     * @return true if the VCF position is one of the virtual telomeric positions 0 or length + 1 of the contig
     */
    private static boolean isTelomericPosition(Contig contig, int pos) {
        return pos == 0 || pos == contig.length() + 1;
    }
}
