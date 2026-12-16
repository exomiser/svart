package org.monarchinitiative.svart.coordinates;

import org.monarchinitiative.svart.ConfidenceInterval;
import org.monarchinitiative.svart.CoordinateSystem;
import org.monarchinitiative.svart.Coordinates;
import org.monarchinitiative.svart.Contig;

import java.util.Objects;

public final class ImpreciseCoordinates implements Coordinates, Comparable<Coordinates> {

    private final CoordinateSystem coordinateSystem;

    private final int start;
    private final int startCiLower;
    private final int startCiUpper;

    private final int end;
    private final int endCiLower;
    private final int endCiUpper;

    private ImpreciseCoordinates(CoordinateSystem coordinateSystem, int start, int startCiLower, int startCiUpper, int end, int endCiLower, int endCiUpper) {
        Objects.requireNonNull(coordinateSystem);
        Coordinates.validateCoordinates(coordinateSystem, start, end);
        this.coordinateSystem = coordinateSystem;

        this.start = start;
        ConfidenceInterval.validateBounds(startCiLower, startCiUpper);
        this.startCiLower = startCiLower;
        this.startCiUpper = startCiUpper;

        this.end = end;
        ConfidenceInterval.validateBounds(endCiLower, endCiUpper);
        this.endCiLower = endCiLower;
        this.endCiUpper = endCiUpper;
    }

    private ImpreciseCoordinates(CoordinateSystem coordinateSystem, int start, ConfidenceInterval startCi, int end, ConfidenceInterval endCi) {
        this(coordinateSystem, start, startCi.lowerBound(), startCi.upperBound(), end, endCi.lowerBound(), endCi.upperBound());
    }

    public static Coordinates of(CoordinateSystem coordinateSystem, int start, ConfidenceInterval startCi, int end, ConfidenceInterval endCi) {
        if (startCi.isPrecise() && endCi.isPrecise()) {
            return new PreciseCoordinates(coordinateSystem, start, end);
        }
        return new ImpreciseCoordinates(coordinateSystem, start, startCi.lowerBound(), startCi.upperBound(), end, endCi.lowerBound(), endCi.upperBound());
    }

    @Override
    public CoordinateSystem coordinateSystem() {
        return coordinateSystem;
    }

    @Override
    public int start() {
        return start;
    }

    @Override
    public int end() {
        return end;
    }

    @Override
    public ConfidenceInterval startConfidenceInterval() {
        return new ConfidenceInterval(startCiLower, startCiUpper);
    }

    @Override
    public ConfidenceInterval endConfidenceInterval() {
        return new ConfidenceInterval(endCiLower, endCiUpper);
    }

    @Override
    public Coordinates withCoordinateSystem(CoordinateSystem coordinateSystem) {
        if (coordinateSystem == this.coordinateSystem) {
            return this;
        }
        return new ImpreciseCoordinates(coordinateSystem, startWithCoordinateSystem(coordinateSystem), startCiLower, startCiUpper, endWithCoordinateSystem(coordinateSystem), endCiLower, endCiUpper);
    }

    @Override
    public boolean isPrecise() {
        return false;
    }

    @Override
    public Coordinates asPrecise() {
        return new PreciseCoordinates(coordinateSystem, start, end);
    }

    @Override
    public Coordinates invert(Contig contig) {
        return new ImpreciseCoordinates(coordinateSystem, invertEnd(contig), endConfidenceInterval().invert(), invertStart(contig), startConfidenceInterval().invert());
    }

    @Override
    public Coordinates extend(int upstream, int downstream) {
        if (upstream == 0 && downstream == 0) {
            return this;
        }
        return new ImpreciseCoordinates(coordinateSystem(), start() - upstream, startCiLower, startCiUpper, end() + downstream, endCiLower, endCiUpper);    }

    @Override
    public boolean equals(Object o) {
        if (!(o instanceof ImpreciseCoordinates that)) return false;
        return start == that.start && startCiLower == that.startCiLower && startCiUpper == that.startCiUpper && end == that.end && endCiLower == that.endCiLower && endCiUpper == that.endCiUpper && coordinateSystem == that.coordinateSystem;
    }

    @Override
    public int hashCode() {
        return Objects.hash(coordinateSystem, start, startCiLower, startCiUpper, end, endCiLower, endCiUpper);
    }

    @Override
    public int compareTo(Coordinates o) {
        return Coordinates.compare(this, o);
    }

    @Override
    public String toString() {
        return "Coordinates{" +
                "coordinateSystem=" + coordinateSystem +
                ", start=" + start +
                ", startCi=" + startConfidenceInterval() +
                ", end=" + end +
                ", endCi=" + endConfidenceInterval() +
                '}';
    }
}
