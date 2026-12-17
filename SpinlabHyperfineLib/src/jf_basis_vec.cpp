/*
    This file is part of the AeF-hyperfine-structure program. 
    
    AeF-hyperfine-structure is free software: you can redistribute it and/or
    modify it under the terms of the GNU General Public License as published
    by the Free Software Foundation, either version 3 of the License, or 
    (at your option) any later version.

    AeF-hyperfine-structure is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for
    more details.

    You should have received a copy of the GNU General Public License along with
    AeF-hyperfine-structure. If not, see <https://www.gnu.org/licenses/>.
*/
#include "pch.h"
#include <aef/raf_constants.h>
#include <aef/aef.h>
#include "aef/jf_basis_vec.h"

//#define _USE_TEST_COEFFS

namespace aef {
#ifdef _USE_TEST_COEFFS
    namespace hfs_coeff = raf_constants::test;
#else
    namespace hfs_coeff = raf_constants;
#endif

    int jf_basis_vec::index() const {
        int offset = (int)(8 * n * n);
        if (j > n) {
            offset += (int)(8 * n);
        }
        if (f1 > j) {
            offset += (int)(4 * j);
        }

        if (f > f1) {
            offset += (int)(2 * f1);
        }

        offset += (int)(m_f + f);

        return offset;
    }

    dcomplex jf_basis_vec::H_rot() const {
        const double nsq = Nmag();
        const double jsq = Jmag();
        const double nds = n_dot_s();

        using namespace hfs_coeff;
        return B * nsq - D * nsq * nsq + (gamma + delta * nsq) * nds;
    }

    dcomplex jf_basis_vec::H_hfs(jf_basis_vec other) const {
        if (f != other.f || other.m_f != m_f) return 0;

        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;


        // H_hfs = hfs_heavy_nucleus + hfs_light_nucleus + hfs_I1dotI2

#ifdef SHARE_WIGNER
        // pre-compute wigner symbols
        const double w6j_jpsnsj = w6j(jp, S, n, S, j, 1);
        const double w6j_f1jpj = w6j(f1, jp, I_1, 1, I_1, j);
        const double w6j_f1pjpjf1 = w6j(f1p, jp, I_1, j, f1, j);
        const double w6j_ff1pf1 = w6j(f, f1p, I_2, 1, I_2, f1);
        const double w6j_jpnsnj = w6j(jp, n, S, n, j, 1); // for NSR

        const double w3j_n2np = w3j(n, 2, np, 0, 0, 0);
        const double w9j_nnpsspjjp = w9j(n, np, 2, S, S, 1, j, jp, 1);

        // hyperfine structure resulting from the heavy nucleus $^{225}Ra$
        dcomplex hfs_Ra = this->H_hfs_fermi_1(other, w6j_jpsnsj, w6j_f1jpj) +
            this->H_hfs_dipole_1(other, w3j_n2np, w6j_f1jpj, w9j_nnpsspjjp) +
            this->H_hfs_nsr_1(other, w6j_jpsnsj, w6j_f1jpj);
        // hyperfine structure resulting from the light nucleus $^{19}F$
        dcomplex hfs_F = this->H_hfs_fermi_2(other, w6j_jpsnsj, w6j_f1pjpjf1, w6j_ff1pf1) +
            this->H_hfs_dipole_2(other, w3j_n2np, w6j_f1pjpjf1, w6j_ff1pf1, w9j_nnpsspjjp) +
            this->H_hfs_nsr_2(other, w6j_jpnsnj, w6j_f1pjpjf1, w6j_ff1pf1);
        dcomplex hfs_I1dotI2 = 0;
#else
        dcomplex hfs_Ra = H_hfs_fermi_1(other) + H_hfs_dipole_1(other) + H_hfs_nsr_1(other);
        dcomplex hfs_F = H_hfs_fermi_2(other) + H_hfs_dipole_2(other) + H_hfs_nsr_2(other);
        dcomplex hfs_I1dotI2 = 0;
#endif
        // note: all sources I have seen ignore the nuclear spin-nuclear spin term
        // it's probably too small to matter under this approximation anyways
        return hfs_Ra + hfs_F; // +hfs_I1dotI2;
    }

    dcomplex jf_basis_vec::H_st(jf_basis_vec other, double E_z) const {
        const spin np = other.n;
        const spin jp = other.j;
        const spin f1p = other.f1;
        const spin fp = other.f;
        const spin m_fp = other.m_f;
        using namespace hfs_coeff;
        if (m_f != m_fp) {
            return 0;
        }
        // stark scale in MHz
        const double scale = hfs_coeff::mu_e * E_z;

        // factors have been calculated in Nusgart Logbook Volume 8 pg 50 and pg 51
        dcomplex xi_factors = xi(n, np) * xi(j, jp) * xi(f1, f1p) * xi(f, fp);
        dcomplex threej_factors = w3j(f, 1, fp, -m_f, 0, m_f) * w3j(n, 1, np, 0, 0, 0);
        dcomplex sixj_factors = w6j(f, 1, fp, f1p, half, f1) * w6j(f1, 1, f1p, jp, half, j) * w6j(j, 1, jp, np, half, n);
        dcomplex phase = parity(half - m_f);
        dcomplex angular = xi_factors * threej_factors * sixj_factors * phase;
        return scale * angular;
    }

    dcomplex jf_basis_vec::H_dev(jf_basis_vec other, double K) const {
        const spin np = other.n;
        const spin jp = other.j;
        const spin f1p = other.f1;
        const spin fp = other.f;
        const spin m_fp = other.m_f;

        // Prefactor
        // TODO check if this is correct
        dcomplex prf = K * xi(f, fp) * xi(j, jp) * xi(n, np) * xi(f1, f1p) * parity(half-m_f);
        constexpr double sqrt_5_14 = constexpr_sqrt(5.0 / 14.0);
        // 3j factors involving f and m_f
        dcomplex f3f = sqrt_5_14 * w3j(f, 4, fp, -m_f, 4, m_fp) + sqrt_5_14 * w3j(f, 4, fp, -m_f, -4, m_fp) + w3j(f, 4, fp, -m_f, 0, m_fp);
        // 3j factor involving n --> this is a constraint on n and n'
        dcomplex f3n = w3j(n, 4, np, 0, 0, 0);
        // there need to be factors involving f1 and f1p
        //dcomplex f6j = w6j(f, 4, fp, jp, half, j) * w6j(j, 4, jp, np, half, n);
        // this is a complete guess TODO WARNING
        dcomplex f6j = w6j(f, 4, fp, f1p, half, f1) * w6j(f1, 4, f1p, jp, half, j) * w6j(j, 4, jp, np, half, n);
        // TODO
        return prf * f3f * f3n * f6j;
    }

    // MDA operators
    dcomplex jf_basis_vec::d10(jf_basis_vec other) const {
        const spin np = other.n;
        const spin jp = other.j;
        const spin f1p = other.f1;
        const spin fp = other.f;
        const spin m_fp = other.m_f;
        using namespace hfs_coeff;
        
        // // factors have been calculated in Nusgart Logbook Volume 8 pg 50 and pg 51
        dcomplex xi_factors = xi(f, fp) * xi(f1, f1p) * xi(j, jp) * xi(n, np);
        // The difference between d1p is right here,--|
        // change that factor to p for d1p as per the |
        // Wigner-Eckhart theorem                     v
        dcomplex threej_factors = w3j(f, 1, fp, -m_f, 0, m_fp) * w3j(n, 1, np, 0, 0, 0);
        dcomplex sixj_factors = w6j(f, 1, fp, f1p, half, f1) * w6j(f1, 1, f1p, jp, half, j) * w6j(j, 1, jp, np, half, n);
        dcomplex phase = parity(half - m_f);
        return xi_factors * threej_factors * sixj_factors * phase;
    }

    dcomplex jf_basis_vec::d11(jf_basis_vec other) const {
        const spin np = other.n;
        const spin jp = other.j;
        const spin f1p = other.f1;
        const spin fp = other.f;
        const spin m_fp = other.m_f;
        using namespace hfs_coeff;

        // // factors have been calculated in Nusgart Logbook Volume 8 pg 50 and pg 51
        dcomplex xi_factors = xi(f, fp) * xi(f1, f1p) * xi(j, jp) * xi(n, np);
        // The difference between d1p is right here,--|
        // change that factor to p for d1p as per the |
        // Wigner-Eckhart theorem                     v
        dcomplex threej_factors = w3j(f, 1, fp, -m_f, 1, m_fp) * w3j(n, 1, np, 0, 0, 0);
        dcomplex sixj_factors = w6j(f, 1, fp, f1p, half, f1) * w6j(f1, 1, f1p, jp, half, j) * w6j(j, 1, jp, np, half, n);
        dcomplex phase = parity(half - m_f);
        return xi_factors * threej_factors * sixj_factors * phase;
    }

    dcomplex jf_basis_vec::d1t(jf_basis_vec other) const {
        const spin np = other.n;
        const spin jp = other.j;
        const spin f1p = other.f1;
        const spin fp = other.f;
        const spin m_fp = other.m_f;
        using namespace hfs_coeff;

        // // factors have been calculated in Nusgart Logbook Volume 8 pg 50 and pg 51
        dcomplex xi_factors = xi(f, fp) * xi(f1, f1p) * xi(j, jp) * xi(n, np);
        // The difference between d1p is right here,--|
        // change that factor to p for d1p as per the |
        // Wigner-Eckhart theorem                     v
        dcomplex threej_factors = w3j(f, 1, fp, -m_f, -1, m_fp) * w3j(n, 1, np, 0, 0, 0);
        dcomplex sixj_factors = w6j(f, 1, fp, f1p, half, f1) * w6j(f1, 1, f1p, jp, half, j) * w6j(j, 1, jp, np, half, n);
        dcomplex phase = parity(half - m_f);
        return xi_factors * threej_factors * sixj_factors * phase;
    }


    std::string jf_basis_vec::ket_string() const {
        return fmt::format("|n={}, j={}, f1={}, f={}, m_f={}>", n, j, f1, f, m_f);
    }

    std::string jf_basis_vec::ket_csv_str() const {
        return fmt::format("|n={} j={} f1={} f={} m_f={}>", n, j, f1, f, m_f);
    }

    jf_basis_vec jf_basis_vec::from_index(int idx) {
        int n = (int)sqrt(idx / 8.0);
        idx -= 8 * n * n;

        spin j;
        if (idx >= 8 * n) {
            j = n + half;
            idx -= 8 * n;
        } else {
            j = n - half;
        }

        spin f1;
        if (idx >= 4 * j) {
            f1 = j + 0.5;
            idx -= (int)(4 * j);
        } else {
            f1 = j - 0.5;
        }
        spin f;

        if (idx >= 2 * f1) {
            f = f1 + half;
            idx -= (int)(2 * f1);
        } else {
            f = f1 - half;
        }

        spin m_f = idx - f;

        return jf_basis_vec(n, j, f1, f, m_f);
    }

    int jf_basis_vec::index_of_n(spin n) {
        return (int)(8 * n * n);
    }

    std::string jf_basis_vec::get_coeff_set() {
#ifdef _USE_TEST_COEFFS
        return "Test coeffs (hfs on nucleus 2 set to zero)";
#else
        return "Prod 225RaF coeffs (based on published data)";
#endif
    }

    // HFS parts
    // Formulas here taken from Chem Phys 71, 389 (1982) [https://doi.org/10.1016/0301-0104(82)85045-3]
    dcomplex jf_basis_vec::H_hfs_fermi_1(jf_basis_vec other) const {
        // Formulas here taken from Chem Phys 71, 389 (1982) [https://doi.org/10.1016/0301-0104(82)85045-3]
        if (n != other.n || f1 != other.f1 || f != other.f) return 0;
        constexpr double b_Fermi_Ra = hfs_coeff::b_Ra + hfs_coeff::c_Ra / 3.0;
        const double jp = other.j;
        spin t = n + S + j + jp + I_1 + f1 + 1;
        constexpr double mag_coeff = 3.0 / 2.0; // = q_mag(S)* q_mag(I_1); // switched to avoid numerical error
        double coeff = b_Fermi_Ra * mag_coeff * xi_prime(j, jp);
        double angular = w6j(jp, S, n, S, j, 1) * w6j(f1, jp, I_1, 1, I_1, j);
        return parity(t) * coeff * angular;
    }

    dcomplex jf_basis_vec::H_hfs_fermi_1(jf_basis_vec other, double w6j_jpsn, double w6j_f1jpj) const {
        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;
        using namespace hfs_coeff;

        if (n != np || f1 != f1p || f != fp) return 0.0;
        constexpr double b_Fermi_Ra = b_Ra + c_Ra / 3.0;
        spin t = n + S + j + jp + I_1 + f1 + 1;
        constexpr double mag_coeff = b_Fermi_Ra * q_mag(S) * q_mag(I_1);
        double coeff = mag_coeff * xi_prime(j, jp);
        return parity(t) * coeff * w6j_jpsn * w6j_f1jpj;
    }

    dcomplex jf_basis_vec::H_hfs_dipole_1(jf_basis_vec other) const {
        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;

        if (f != fp || f1 != f1p) return 0.0;
        double w3j_n2np = w3j(n, 2, np, 0, 0, 0);
        double w6j_f1jpj = w6j(f1, jp, I_1, 1, I_1, j);
        double w9j_nnpsspjjp = w9j(n, np, 2, S, S, 1, j, jp, 1);

        return this->H_hfs_dipole_1(other, w3j_n2np, w6j_f1jpj, w9j_nnpsspjjp);
    }

    dcomplex jf_basis_vec::H_hfs_dipole_1(jf_basis_vec other, double w3j_n2np, double w6j_f1jpj, double w9j_nnpsspjjp) const {
        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;
        using namespace hfs_coeff;

        if (f1 != f1p || f != fp) return 0.0;
        constexpr double coeff = c_Ra * constexpr_sqrt(10.0 / 3.0) * q_mag(S) * q_mag(I_1);
        double mag = coeff * xi_prime(n, np) * xi_prime(j, jp);
        const spin t = n + jp + I_1 + f1 + 1;
        return mag * parity(t) * w3j_n2np * w6j_f1jpj * w9j_nnpsspjjp;
    }

    dcomplex jf_basis_vec::H_hfs_nsr_1(jf_basis_vec other) const {
        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;

        if (n != np || f1 != f1p || f != fp) return 0.0;
        const double w6j_jpnsnj = w6j(jp, n, S, n, j, 1);
        const double w6j_f1jpj = w6j(f1, jp, I_1, 1, I_1, j);
        return this->H_hfs_nsr_1(other, w6j_jpnsnj, w6j_f1jpj);
    }

    dcomplex jf_basis_vec::H_hfs_nsr_1(jf_basis_vec other, double w6j_jpnsnj, double w6j_f1jpj) const {
        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;
        using namespace hfs_coeff;

        if (n != np || f1 != f1p || f != fp) return 0.0;
        const spin t = n + S + 2 * jp + I_1 + f1 + 1;
        const double mag = constexpr_sqrt(10.0 / 3.0) * c_I_Ra * xi_prime(j, jp) * q_mag(n) * q_mag(I_1);

        return parity(t) * mag * w6j_jpnsnj * w6j_f1jpj;
    }

    // light nucleus
    dcomplex jf_basis_vec::H_hfs_fermi_2(jf_basis_vec other) const {
        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;

        if (n != np || f != fp) return 0;

        const double w6j_jpsnsj = w6j(jp, S, n, S, j, 1);
        const double w6j_f1pjpjf1 = w6j(f1p, jp, I_1, j, f1, 1);
        const double w6j_ff1pf1 = w6j(f, f1p, I_2, 1, I_2, f1);

        return this->H_hfs_fermi_2(other, w6j_jpsnsj, w6j_f1pjpjf1, w6j_ff1pf1);
    }

    dcomplex jf_basis_vec::H_hfs_fermi_2(jf_basis_vec other, double w6j_jpsn, double w6j_f1pjpjf1, double w6j_ff1pf1) const {
        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;
        using namespace hfs_coeff;

        if (n != np || f != fp) return 0;

        constexpr double b_Fermi_F = b_F + c_F / 3.0;
        spin t = n + S + 2 * j + I_1 + I_2 + 2 * f1p + f;
        constexpr double mag_coeff = b_Fermi_F * q_mag(S) * q_mag(I_2);
        double mag = mag_coeff * xi_prime(f1, f1p) * xi_prime(j, jp);

        return parity(t) * mag * w6j_jpsn * w6j_f1pjpjf1 * w6j_ff1pf1;
    }

    dcomplex jf_basis_vec::H_hfs_dipole_2(jf_basis_vec other, double w3j_n2np, double w6j_f1pjpjf1, double w6j_ff1pf1, double w9j_nnpsspjjp) const {
        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;
        using namespace hfs_coeff;

        if (f != fp) return 0.0;
        const spin t = n + j + 2 * f1p + I_1 + I_2 + f;
        constexpr double mag_coeff = c_F * constexpr_sqrt(10.0 / 3.0) * q_mag(S) * q_mag(I_2);
        const double mag = mag_coeff * xi_prime(n, np) * xi_prime(j, jp) * xi_prime(f1, f1p);

        return parity(t) * mag * w3j_n2np * w6j_f1pjpjf1 * w6j_ff1pf1 * w9j_nnpsspjjp;
    }

    dcomplex jf_basis_vec::H_hfs_dipole_2(jf_basis_vec other) const {
        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;
        using namespace hfs_coeff;

        if (f != fp) return 0.0;

        const double w3j_n2np = w3j(n, 2, np, 0, 0, 0);
        const double w6j_f1pjpjf1 = w6j(f1p, jp, I_1, j, f1, 1);
        const double w6j_ff1pf1 = w6j(f, f1p, I_2, 1, I_2, f1);
        const double w9j_nnpsspjjp = w9j(n, np, 2, S, S, 1, j, jp, 1);

        return this->H_hfs_dipole_2(other, w3j_n2np, w6j_f1pjpjf1, w6j_ff1pf1, w9j_nnpsspjjp);
    }

    dcomplex jf_basis_vec::H_hfs_nsr_2(jf_basis_vec other) const {
        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;

        if (n != np || f != fp) return 0.0;

        const double w6j_jpnsnj = w6j(jp, n, S, n, j, 1);
        const double w6j_f1pjpjf1 = w6j(f1p, jp, I_1, j, f1, 1);
        const double w6j_ff1pf1 = w6j(f, f1p, I_2, 1, I_2, f1);

        return this->H_hfs_nsr_2(other, w6j_jpnsnj, w6j_f1pjpjf1, w6j_ff1pf1);
    }

    dcomplex jf_basis_vec::H_hfs_nsr_2(jf_basis_vec other, double w6j_jpnsnj, double w6j_f1pjpjf1, double w6j_ff1pf1) const {
        const double np = other.n;
        const double jp = other.j;
        const double f1p = other.f1;
        const double fp = other.f;
        using namespace hfs_coeff;

        if (n != np || f != fp) return 0;
        const spin t = n + S + j + jp + I_1 + I_2 + 2 * f1p + f;
        const double mag = c_I_F * q_mag(I_2) * q_mag(n) * xi_prime(j, jp) * xi_prime(f1, f1p);

        return parity(t) * mag * w6j_jpnsnj * w6j_f1pjpjf1 * w6j_ff1pf1;
    }


    /// <summary>
    /// Evaluates the three cartesian matrix elements of the molecular electric dipole moment operator
    /// between two j-basis states "this" and "other" as &lt;this| \vec{\mu_{E,mol}} |other&gt;
    /// </summary>
    /// <param name="other">the "other</param>
    /// <returns>&lt;this| \vec{\mu_{E,mol}} |other&gt;</returns>
    std::array<dcomplex, 3> jf_basis_vec::molec_edm(jf_basis_vec other) const {
        using namespace std::complex_literals;

        // delegate to spherical tensor to keep implementation in one place
        auto [mue_t, mue_0, mue_1] = molec_edm_sph(other);

        constexpr double inv_sqrt2 = 1 / std::numbers::sqrt2;

        // cartesian form
        dcomplex mue_x = (mue_t - mue_1) * inv_sqrt2;
        dcomplex mue_y = (mue_t + mue_1) * 1i * inv_sqrt2;
        dcomplex mue_z = mue_0;

        return std::array<dcomplex, 3>({ mue_x, mue_y, mue_z });
    }

    /// <summary>
    /// Evaluates the three spherical tensor matrix elements of the molecular electric dipole moment operator
    /// between two j-basis states "this" and "other" as &lt;this| \vec{\mu_{E,mol}} |other&gt;
    /// The result array is ordered as p=-1, 0, 1
    /// </summary>
    /// <param name="other">the "other</param>
    /// <returns>&lt;this| T^1_p(\mu_{E,mol}) |other&gt; in order p=-1, 0, 1</returns>
    std::array<dcomplex, 3> jf_basis_vec::molec_edm_sph(jf_basis_vec other) const {
        const spin np = other.n;
        const spin jp = other.j;
        const spin f1p = other.f1;
        const spin fp = other.f;
        const spin m_fp = other.m_f;

        // factors have been calculated in Nusgart Logbook Volume 8 pg 50 and pg 51
        dcomplex xi_factors = xi(n, np) * xi(j, jp) * xi(f1, f1p) * xi(f, fp);
        dcomplex threej_factors = w3j(f, 1, fp, -m_f, 0, m_f) * w3j(n, 1, np, 0, 0, 0);
        dcomplex sixj_factors = w6j(f, 1, fp, f1p, half, f1) * w6j(f1, 1, f1p, jp, half, j) * w6j(j, 1, jp, np, half, n);
        dcomplex phase = -parity(half - m_f); // add extra negative sign to account for negative in Stark 
        dcomplex angular = xi_factors * threej_factors * sixj_factors * phase;

        using hfs_coeff::mu_e;
        using namespace std::complex_literals;

        // technically this isn't the "true" reduced matrix element from the Wigner-Eckhart theorem
        // using the conventions in Carrington and Brown since it already has the phase factor
        dcomplex reduced_mat_elt = mu_e * angular;

        double we_factor_t = w3j(f, 1, fp, -m_f, -1, m_fp);
        double we_factor_0 = w3j(f, 1, fp, -m_f, 0,  m_fp);
        double we_factor_1 = w3j(f, 1, fp, -m_f, 1,  m_fp);

        // spherical tensor operator form
        dcomplex mue_t = we_factor_t * reduced_mat_elt;
        dcomplex mue_0 = we_factor_0 * reduced_mat_elt;
        dcomplex mue_1 = we_factor_1 * reduced_mat_elt;

        return std::array<dcomplex, 3>({ mue_t, mue_0, mue_1 });
    }

    /// <summary>
    /// Evaluates the three cartesian matrix elements of the molecular magnetic dipole moment operator
    /// between two j-basis states "this" and "other" as &lt;this| \vec{\mu_{B,mol}} |other&gt;
    /// </summary>
    /// <param name="other"></param>
    /// <returns>&lt;this| \vec{\mu_{B,mol}} |other&gt;</returns>
    std::array<dcomplex, 3> jf_basis_vec::molec_mdm(jf_basis_vec other) const {
        using namespace std::complex_literals;

        constexpr double inv_sqrt2 = 1 / std::numbers::sqrt2;

        auto [mub_t, mub_0, mub_1] = molec_mdm_sph(other);

        // cartesian form
        dcomplex mub_x = (mub_t - mub_1) * inv_sqrt2;
        dcomplex mub_y = (mub_t + mub_1) * 1i * inv_sqrt2;
        dcomplex mub_z = mub_0;

        return std::array<dcomplex, 3>({ mub_x, mub_y, mub_z });
    }

    /// <summary>
    /// Evaluates the three cartesian matrix elements of the molecular magnetic dipole moment operator
    /// between two j-basis states "this" and "other" as &lt;this| \vec{\mu_{B,mol}} |other&gt;
    /// </summary>
    /// <param name="other"></param>
    /// <returns>&lt;this| \vec{\mu_{B,mol}} |other&gt;</returns>
    std::array<dcomplex, 3> jf_basis_vec::molec_mdm_sph(jf_basis_vec other) const {
        const spin np = other.n;
        const spin jp = other.j;
        const spin f1p = other.f1;
        const spin fp = other.f;
        const spin m_fp = other.m_f;

        constexpr spin i1 = half;
        constexpr spin i2 = half;
        constexpr spin s = half;
        constexpr spin i1p = half;
        constexpr spin i2p = half;
        constexpr spin sp = half;

        using namespace hfs_coeff;
        using namespace std::complex_literals;

        double we_factor_t = w3j(f, 1, fp, -m_f, -1, m_fp);
        double we_factor_0 = w3j(f, 1, fp, -m_f, 0, m_fp);
        double we_factor_1 = w3j(f, 1, fp, -m_f, 1, m_fp);
        // there are multiple possible contributions to the molecular mdm
        // including one from the electron magnetic moment, a magnetic moment induced by molecular rotation,
        // and two from the nuclear magnetic moments
        // TODO evaluate these matrix elements in the jf basis

        // electron mag moment
        dcomplex rme_S = 0;
        if (n == np) {
            dcomplex parity_S = parity(half + n - m_f);
            constexpr double s_we_mag = constexpr_sqrt(s * (s + 1) * (2 * s + 1));
            dcomplex prf_S = s_we_mag * xi(j, jp) * xi(f1, f1p) * xi(f, fp);
            dcomplex w6j_S = w6j(j, 1, jp, s, n, sp) * w6j(f1, 1, f1p, jp, i1, j) * w6j(f, 1, fp, f1p, i2, f1);
            rme_S = g_S * constants::mu_bohr * parity_S * prf_S * w6j_S;
        }
        // nuclear magnetic moment
        dcomplex rme_I1 = 0;
        if (n == np && j == jp) {
            constexpr double i1_we_mag = constexpr_sqrt(i1 * (i1 + 1) * (2 * i1 + 1));
            dcomplex parity_I = parity(1 + j - m_f);
            dcomplex prf_I = xi(f1, f1p) * xi(f, fp);
            dcomplex w6j_I = w6j(f1, 1, f1p, i1, j, i1p) * w6j(f, 1, fp, f1p, i2, f1);
            rme_I1 = g_I1 * constants::mu_nuclear * parity_I * prf_I * w6j_I;
        }

        dcomplex rme_I2 = 0;
        if (n == np && j == jp && f1 == f1p) {
            constexpr double i2_we_mag = constexpr_sqrt(i2 * (i2 + 1) * (2 * i2 + 1));
            dcomplex parity_I = parity(1 + i2 + f1 - m_f);
            dcomplex prf_I = xi(f, fp);
            dcomplex w6j_I = w6j(f, 1, fp, i2p, f1, i2);
            rme_I2 = g_I2 * constants::mu_nuclear * parity_I * prf_I * w6j_I;
        }
        // rotational magnetic moment
        dcomplex rme_N = 0;
        if (j == jp && f == fp && n == np) {
            constexpr double thlf = 3 * half;
            double n_we_mag = sqrt(n * (n + 1) * (2 * n + 1));
            dcomplex parity_N = parity(thlf + n - m_f);
            dcomplex prf_N = n_we_mag * xi(n, np) * xi(j, jp) * xi(f, fp);
            dcomplex w6j_N = 0 * w6j(f1, 1, f1p, jp, i1, j) * w6j(f, 1, fp, f1p, i2, f1);;
            rme_N = g_N * constants::mu_nuclear * parity_N * prf_N * w6j_N;
        }
        // full reduced matrix element is the sum of the three contributions
        dcomplex reduced_mat_elt = rme_S + rme_I1 + rme_I2 + rme_N;
        // spherical tensor operator form
        dcomplex mub_t = we_factor_t * reduced_mat_elt;
        dcomplex mub_0 = we_factor_0 * reduced_mat_elt;
        dcomplex mub_1 = we_factor_1 * reduced_mat_elt;

        return std::array<dcomplex, 3>({ mub_t, mub_0, mub_1 });
    }

    /// <summary>
    /// Evaluates the dot product of the electron spin with the internuclear axis.
    /// The "electron EDM"-like CP-violating energy shift is proportional to this operator.
    /// Note that "electron EDM"-like includes unpolarized CP-violating nucleus-electron interactions.
    /// </summary>
    /// <param name="other">The other state</param>
    /// <returns>The reduced matrix element &lt;other||\vec{S}\cdot\vec{d}||this&gt; </returns>
    dcomplex jf_basis_vec::S_dot_ina(jf_basis_vec other) const {
        const spin np = other.n;
        const spin jp = other.j;
        const spin f1p = other.f1;
        const spin fp = other.f;
        const spin m_fp = other.m_f;

        constexpr spin i1 = half;
        constexpr spin i2 = half;
        constexpr spin s = half;
        constexpr spin ip = half;
        constexpr spin sp = half;
        
        // \vec{S}\cdot\vec{d} is a scalar operator and conserves j
        if (f != fp || m_f != m_fp || j != jp) {
            return 0;
        }
        
        constexpr double s_we_mag = constexpr_sqrt(s * (s + 1) * (2 * s + 1));
        dcomplex prf = s_we_mag * xi(n, np) * xi(j, jp) * xi(f1, f1p) * xi(f, fp) / sqrt(2*jp+1);
        dcomplex phase = parity(3*half - m_f);
        dcomplex f3j = w3j(f, 0, fp, -m_f, 0, m_fp) * w3j(n, 1, np, 0, 0, 0);
        dcomplex f6j = w6j(f, 1, fp, f1p, i2, f1) * w6j(f1, 1, f1p, jp, i1, j) * w6j(n, sp, j, s, n, 1);
        
        return prf * phase * f3j * f6j;
    }

    /// <summary>
    /// Evaluates the dot product of the heavy nuclear spin with the internuclear axis.
    /// The CP-violating "NSM"-like energy shift induced by 225Ra is proportional to this operator.
    /// Note that "NSM"-like includes spin-polarized CP-violating nucleus-electron interactions.
    /// </summary>
    /// <param name="other">The other state</param>
    /// <returns>The reduced matrix element &lt;other||\vec{S}\cdot\vec{d}||this&gt; </returns>
    dcomplex jf_basis_vec::I1_dot_ina(jf_basis_vec other) const {
        const spin np = other.n;
        const spin jp = other.j;
        const spin f1p = other.f1;
        const spin fp = other.f;
        const spin m_fp = other.m_f;

        constexpr spin i1 = half;
        constexpr spin i2 = half;
        constexpr spin s = half;
        constexpr spin ip = half;
        constexpr spin sp = half;
        
        // \vec{I_1}\cdot\vec{d} is a scalar operator and conserves f1
        if (f != fp || m_f != m_fp || f1 != f1p) {
            return 0;
        }
        
        constexpr double i1_we_mag = constexpr_sqrt(i1 * (i1 + 1) * (2 * i1 + 1));
        dcomplex prf = i1_we_mag * xi(n, np) * xi(j, jp) * xi(f1, f1p) * xi(f, fp) / sqrt(2*f1+1);
        dcomplex phase = parity(half - m_f);
        dcomplex f3j = w3j(f, 0, fp, -m_f, 0, m_fp) * w3j(n, 1, np, 0, 0, 0);
        dcomplex f6j = w6j(f, 0, fp, f1p, i2, f1) * w6j(i1, jp, f1, j, i1, 1) * w6j(j, 1, jp, np, s, n);
        
        dcomplex ret = prf * phase * f3j * f6j;

        return ret;
    }

    /// <summary>
    /// Evaluates the dot product of the light nuclear spin with the internuclear axis.
    /// The CP-violating "NSM"-like energy shift induced by 19F is proportional to this operator.
    /// Note that "NSM"-like includes spin-polarized CP-violating nucleus-electron interactions.
    /// </summary>
    /// <param name="other">The other state</param>
    /// <returns>The reduced matrix element &lt;other||\vec{S}\cdot\vec{d}||this&gt; </returns>
    dcomplex jf_basis_vec::I2_dot_ina(jf_basis_vec other) const {
        const spin np = other.n;
        const spin jp = other.j;
        const spin f1p = other.f1;
        const spin fp = other.f;
        const spin m_fp = other.m_f;

        constexpr spin i1 = half;
        constexpr spin i2 = half;
        constexpr spin s = half;
        constexpr spin ip = half;
        constexpr spin sp = half;
        
        // TODO implement with correct forms
        // \vec{S}\cdot\vec{d} is a scalar operator and conserves j
        if (f != fp || m_f != m_fp || j != jp) {
            return 0;
        }
        
        constexpr double i2_we_mag = constexpr_sqrt(i2 * (i2 + 1) * (2 * i2 + 1)); // = sqrt(3/2)
        dcomplex prf = i2_we_mag * xi(n, np) * xi(j, jp) * xi(f1, f1p);
        dcomplex phase = parity(3.0/2.0 - f);
        dcomplex f3j = w3j(n, 1, np, 0, 0, 0);
        dcomplex f6j = w6j(j, 1, jp, np, s, n) * w6j(f1, 1, f1p, jp, i1, j) * w6j(i2, f1p, f, f1, i2, 1);
        
        return prf * phase * f3j * f6j;
    }
};

std::ostream& operator<<(std::ostream& os, jf_basis_vec& v) {
    return (os << fmt::format("|n={}, j={}, f_1={}, f={}, m_f={}>", v.n, v.j, v.f1, v.f, v.m_f));
}

bool operator==(const jf_basis_vec& v1, const jf_basis_vec& v2) {
    if (v1.n != v2.n) return false;
    if (v1.j != v2.j) return false;
    if (v1.f1 != v2.f1) return false;
    if (v1.f != v2.f) return false;
    if (v1.m_f != v2.m_f) return false;
    return true;
}
