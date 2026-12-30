package lensing.physics;

import static java.lang.Math.*;

public record Vec2(double x, double y) {
    public static final Vec2 ZERO = new Vec2(0, 0);

    public Vec2 {
        if (!Double.isFinite(x) || !Double.isFinite(y))
            throw new IllegalArgumentException("Coordinates must be finite");
    }

    public static Vec2 direction(double phi) { return new Vec2(cos(phi), sin(phi)); }
    public Vec2 plus(Vec2 v) { return new Vec2(x + v.x, y + v.y); }
    public Vec2 minus(Vec2 v) { return new Vec2(x - v.x, y - v.y); }
    public Vec2 scale(double k) { return new Vec2(k * x, k * y); }
    public double dot(Vec2 v) { return x * v.x + y * v.y; }
    public double cross(Vec2 v) { return x * v.y - y * v.x; }
    public double norm() { return hypot(x, y); }
    public double squared() { return dot(this); }
    public boolean isZero() { return x == 0 && y == 0; }
}
