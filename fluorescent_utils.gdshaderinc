// Approximation of erf(x) using Abramowitz & Stegun formula 7.1.26.
float erf(float x) {
	float sign_ = 1.0;
	if (x < 0.0) {
		sign_ = -1.0;
		x = -x;
	}

	// Abramowitz & Stegun polynomial coefficients
	float p  =  0.3275911;
	float a1 =  0.254829592;
	float a2 = -0.284496736;
	float a3 =  1.421413741;
	float a4 = -1.453152027;
	float a5 =  1.061405429;

	float t  = 1.0 / (1.0 + p * x);
	float t2 = t * t;
	float t3 = t2 * t;
	float t4 = t3 * t;
	float t5 = t4 * t;

	float result = 1.0 - (a1*t + a2*t2 + a3*t3 + a4*t4 + a5*t5) * exp(-x * x);

	return sign_ * result;
}


// Computes the maximum allowed fluorescence intensity alpha_max, ensuring
// energy conservation. Depends only on emission parameters (mu_e, sigma_e).
float calculate_alpha_max(float mu_e, float sigma_e) {
	float erf_arg = mu_e / (sqrt(2.0) * sigma_e);
	float denominator = sqrt(PI / 2.0) * sigma_e * (1.0 + erf(erf_arg));
	return 1.0 / denominator;
}


// Mean of the product of two 1D Gaussians.
float gaussian_product_mean(float mu1, float sigma1, float mu2, float sigma2) {
	float s1_sq = sigma1 * sigma1;
	float s2_sq = sigma2 * sigma2;
	return (mu1 * s2_sq + mu2 * s1_sq) / (s1_sq + s2_sq);
}

// Standard deviation of the product of two 1D Gaussians.
float gaussian_product_sigma(float sigma1, float sigma2) {
	float s1_sq = sigma1 * sigma1;
	float s2_sq = sigma2 * sigma2;
	return sqrt((s1_sq * s2_sq) / (s1_sq + s2_sq));
}


// Eq. 18
// Computes alpha_jk: the amplitude of the 2D Gaussian obtained by multiplying
// the fluorescence Gaussian G(alpha, [mu_a, mu_e], Sigma) with basis
// Gaussians g_j(lambda_i) and g_k(lambda_o).
float calculate_alpha_jk(
	float alpha,
	float alpha_gj, float alpha_gk,
	float mu_a,     float mu_e,
	float mu_gj,    float mu_gk,
	float sigma_a,  float sigma_e,
	float sigma_gj, float sigma_gk
) {
	// Overlap factor on the absorption axis (lambda_i)
	float d_a = mu_a - mu_gj;
	float var_sum_a = sigma_a * sigma_a + sigma_gj * sigma_gj;
	float exp_absorption = exp(-(d_a * d_a) / (2.0 * var_sum_a));

	// Overlap factor on the emission axis (lambda_o)
	float d_e = mu_e - mu_gk;
	float var_sum_e = sigma_e * sigma_e + sigma_gk * sigma_gk;
	float exp_emission = exp(-(d_e * d_e) / (2.0 * var_sum_e));

	return alpha * alpha_gj * alpha_gk * exp_absorption * exp_emission;
}


// Computes F_circle_jk
// All parameters are AFTER the Gaussian product (Eq. 18), not the raw
// fluorescence or basis parameters.
float calculate_f_circle_jk(
	float alpha_jk,
	float sigma_j, float sigma_k,
	float mu_j,    float mu_k
) {
	float variance_sum = sigma_j * sigma_j + sigma_k * sigma_k;
	float erf_arg = (mu_j - mu_k) / sqrt(2.0 * variance_sum);

	return PI * alpha_jk * sigma_j * sigma_k * (1.0 - erf(erf_arg));
}

vec3 rgb_to_hsv(vec3 c) {
    float cmax = max(c.r, max(c.g, c.b));
    float cmin = min(c.r, min(c.g, c.b));
    float delta = cmax - cmin;

    // Hue
    float h = 0.0;
    if (delta > 0.0001) {
        if (cmax == c.r) {
            h = mod((c.g - c.b) / delta, 6.0);
        } else if (cmax == c.g) {
            h = (c.b - c.r) / delta + 2.0;
        } else {
            h = (c.r - c.g) / delta + 4.0;
        }
        h /= 6.0;
        if (h < 0.0) h += 1.0;
    }

    // Saturation
    float s = (cmax > 0.0001) ? delta / cmax : 0.0;

    // Value
    float v = cmax;

    return vec3(h, s, v);
}
