package lensing.physics;

/** Square image field sampled from the upper left, with positive y pointing up. */
public record RayTracing(Lens lens, Vec2 source, double sigma, double width, int pixels, int samples) {
    public RayTracing {
        if (!(sigma > 0 && width > 0 && Double.isFinite(sigma) && Double.isFinite(width)
                && pixels > 0 && samples > 0))
            throw new IllegalArgumentException("Invalid Gaussian or sampling field");
    }

    public Vec2 position(double column, double row) {
        double step = width / pixels;
        return new Vec2((column - pixels * .5) * step, (pixels * .5 - row) * step);
    }

    public double pixel(int i, int j) {
        if (i < 0 || i >= pixels || j < 0 || j >= pixels) return Double.NaN;
        // Composite midpoint quadrature over each pixel. A singular ray contributes zero.
        double sum = 0;
        for (int a = 0; a < samples; a++) {
            for (int b = 0; b < samples; b++) {
                Vec2 theta = position(i + (a + .5) / samples, j + (b + .5) / samples);
                if (lens.singularAt(theta)) continue;
                // Inverse ray tracing conserves surface brightness at the mapped source position.
                Vec2 offset = lens.map(theta).minus(source);
                double u = offset.x() / sigma, v = offset.y() / sigma;
                sum += Math.exp(-.5 * (u * u + v * v));
            }
        }
        return sum / ((double) samples * samples);
    }
}
