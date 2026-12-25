// Machine-readable RG-flow output: "flow.json" (metadata) and "flow.jsonl" (one record per iteration).
// Read by tools/flowviewer. The format is documented in docs/docs/output-formats.md.

#ifndef _flow_hpp_
#define _flow_hpp_

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include <fmt/format.h>

#include "traits.hpp"
#include "params.hpp"
#include "step.hpp"
#include "stats.hpp"
#include "eigen.hpp"
#include "invar.hpp"
#include "basicio.hpp"
#include "numerics.hpp" // my_fcmp

#ifndef NRG_PROJECT_VERSION
#define NRG_PROJECT_VERSION "unknown"
#endif

namespace NRG {

namespace flowjson {

inline std::string str(const std::string_view s) {
  std::string out = "\"";
  for (const char c : s) {
    switch (c) {
      case '"': out += "\\\""; break;
      case '\\': out += "\\\\"; break;
      case '\n': out += "\\n"; break;
      case '\r': out += "\\r"; break;
      case '\t': out += "\\t"; break;
      default:
        if (static_cast<unsigned char>(c) < 0x20)
          out += fmt::format("\\u{:04x}", static_cast<unsigned>(static_cast<unsigned char>(c)));
        else
          out += c;
    }
  }
  return out + "\"";
}

// Full precision (shortest round-trip representation); non-finite values become null.
inline std::string num(const double x) { return std::isfinite(x) ? fmt::format("{}", x) : "null"; }
// Complex numbers with a vanishing imaginary part are written as real numbers, otherwise as [re, im].
inline std::string num(const std::complex<double> z) {
  return z.imag() == 0.0 ? num(z.real()) : fmt::format("[{},{}]", num(z.real()), num(z.imag()));
}
// Level energies: 12 significant digits are well below the accuracy of the diagonalization.
inline std::string energy(const double x) { return std::isfinite(x) ? fmt::format("{:.12g}", x) : "null"; }

inline std::string invar(const Invar &I) {
  std::string out = "[";
  for (size_t i = 0; i < I.size(); i++) out += (i ? "," : "") + std::to_string(I.getqn(i));
  return out + "]";
}

} // namespace flowjson

class FlowOutput {
 private:
   const Params &P;
   std::ofstream F; // "flow.jsonl"
   std::string records_file;

   template <typename TABLES> static void write_tables(std::ostream &os, const std::string_view name, const TABLES &tabs, bool &first) {
     if (tabs.nr_tabs() == 0) return;
     os << (first ? "" : ",\n") << "    " << flowjson::str(name) << ": [";
     first = false;
     for (size_t alpha = 0; alpha < tabs.nr_tabs(); alpha++) {
       os << (alpha ? ", " : "") << "[";
       for (size_t n = 0; n < tabs.size(alpha); n++) os << (n ? "," : "") << flowjson::num(tabs(n, alpha));
       os << "]";
     }
     os << "]";
   }

 public:
   static constexpr int format_version = 1;
   explicit FlowOutput(const Params &P_) : P(P_) {}

   // Write "flow.json" and open "flow.jsonl". Called once at the start of the NRG run.
   template <typename SYM, typename COEF>
   void header(const SYM &Sym, const COEF &coef, const std::string &filename = "flow.json", const std::string &records = "flow.jsonl") {
     if (!P.dumpflow) return;
     auto H = safe_open(filename);
     H << "{\n";
     H << "  \"format\": \"nrgljubljana-flow\",\n";
     H << "  \"format_version\": " << format_version << ",\n";
     H << "  \"program\": \"nrg\",\n";
     H << "  \"version\": " << flowjson::str(NRG_PROJECT_VERSION) << ",\n";
     H << "  \"records\": " << flowjson::str(records) << ",\n";
     H << "  \"symtype\": " << flowjson::str(std::string(P.symtype)) << ",\n";
     H << "  \"channels\": " << P.channels << ",\n";
     H << "  \"coeffactor\": " << P.coeffactor << ",\n";
     H << "  \"substeps\": " << (P.substeps ? "true" : "false") << ",\n";
     H << "  \"Ninit\": " << P.Ninit.value() << ",\n";
     H << "  \"Nmax\": " << P.Nmax << ",\n";
     H << "  \"Lambda\": " << flowjson::num(double(P.Lambda)) << ",\n";
     H << "  \"z\": " << flowjson::num(double(P.z)) << ",\n";
     H << "  \"discretization\": " << flowjson::str(std::string(P.discretization)) << ",\n";
     H << "  \"bandrescale\": " << flowjson::num(double(P.bandrescale)) << ",\n";
     H << "  \"betabar\": " << flowjson::num(double(P.betabar)) << ",\n";
     H << "  \"N_convention\": "
       << flowjson::str("N is the iteration number printed in the log (\"Iteration N/Nmax\"; N=0 for the calc0 record "
                        "\"Before NRG iteration\" with Ninit=0). omega = SCALE(N) is the energy scale of the record "
                        "and T = omega/betabar the corresponding temperature.")
       << ",\n";
     H << "  \"energy_unit\": \"omega\",\n";
     // Quantum numbers in storage order
     std::vector<std::string> names(Invar::invdim);
     for (const auto &[name, i] : Invar::names) names[static_cast<size_t>(i)] = name;
     H << "  \"quantum_numbers\": [";
     for (size_t i = 0; i < Invar::invdim; i++)
       H << (i ? ", " : "") << "{\"name\": " << flowjson::str(names[i]) << ", \"type\": " << flowjson::str(typestr(Invar::qntype[i])) << "}";
     H << "],\n";
     H << "  \"invar_singlet\": " << flowjson::invar(Sym.invar_singlet()) << ",\n";
     H << "  \"invar_f\": " << flowjson::invar(Sym.invar_f()) << ",\n";
     // Wilson chain coefficients in the units of the model parameters (bandrescale included), one array per table (channel, then spin block)
     H << "  \"chain\": {\n";
     bool first = true;
     write_tables(H, "xi", coef.xi, first);
     write_tables(H, "zeta", coef.zeta, first);
     write_tables(H, "xiR", coef.xiR, first);
     write_tables(H, "zetaR", coef.zetaR, first);
     write_tables(H, "delta", coef.delta, first);
     write_tables(H, "kappa", coef.kappa, first);
     H << (first ? "" : "\n") << "  },\n";
     H << "  \"matrix_chain\": " << (coef.matrix_chain ? "true" : "false") << ",\n";
     // Resolved solver parameters
     H << "  \"params\": {";
     bool firstp = true;
     P.for_each_param([&H, &firstp](const std::string &key, const std::string &value, const bool supplied) {
       H << (firstp ? "\n" : ",\n") << "    " << flowjson::str(key) << ": {\"value\": " << flowjson::str(value)
         << ", \"supplied\": " << (supplied ? "true" : "false") << "}";
       firstp = false;
     });
     H << "\n  },\n";
     // Verbatim copy of the parameter file, including the model parameters used by the initializer
     std::ifstream fparam("param");
     std::ostringstream text;
     if (fparam) text << fparam.rdbuf();
     H << "  \"param_file\": " << (fparam ? flowjson::str(text.str()) : "null") << "\n";
     H << "}\n";
     safe_close(H, filename);
     F = safe_open(records);
     records_file = records;
   }
   void close() { safe_close(F, records_file); }

   // Append one record. Energies are written in units of omega=SCALE(N), relative to the ground state of the shell.
   template <scalar S, typename MF> void dump(const Step &step, const DiagInfo<S> &diag, const Stats<S> &stats, MF mult) {
     if (!F.is_open() || !step.nrg()) return;
     struct Level {
       double e;
       Invar I;
       bool kept;
     };
     std::vector<Level> levels;
     double Ecut = -1.0;                                                   // highest kept energy
     double Edisc = std::numeric_limits<double>::infinity();               // lowest discarded energy
     size_t nkept = 0, nkept_states = 0, nall = 0;
     for (const auto &[I, eig] : diag) {
       const auto nrkept = eig.getnrkept();
       size_t k = 0;
       for (const auto e : eig.values.all_rel_zero()) {
         const bool kept = k < nrkept;
         levels.push_back({e, I, kept});
         if (kept) {
           Ecut = std::max(Ecut, double(e));
           nkept++;
           nkept_states += mult(I);
         } else
           Edisc = std::min(Edisc, double(e));
         k++;
         nall++;
       }
     }
     std::sort(levels.begin(), levels.end(), [](const auto &a, const auto &b) { return std::tie(a.e, a.I) < std::tie(b.e, b.I); });
     size_t len = std::min<size_t>(levels.size(), P.dumpflow);
     while (len < levels.size() && len > 0 && my_fcmp(levels[len].e, levels[len - 1].e, P.grouptol) == 0) len++; // complete clusters
     const double factor = step.scale() / step.energyscale(); // to units of omega (differs from 1 only if absolute=true)
     F << "{\"N\": " << step.get_trueN() + 1 << ", \"ndx\": " << step.ndx() << ", \"last\": " << (step.last() ? "true" : "false")
       << ", \"omega\": " << flowjson::num(step.energyscale()) << ", \"T\": " << flowjson::num(step.Teff())
       << ", \"E0\": " << flowjson::num(double(stats.total_energy)) << ", \"nlevels\": " << nall << ", \"nkept\": " << nkept
       << ", \"nkept_states\": " << nkept_states << ", \"Ecut\": " << (nkept ? flowjson::energy(Ecut * factor) : "null")
       << ", \"Edisc\": " << flowjson::energy(Edisc * factor) << ", \"levels\": [";
     for (size_t i = 0; i < len; i++) {
       const auto &l = levels[i];
       F << (i ? "," : "") << "[" << flowjson::energy(l.e * factor) << "," << flowjson::invar(l.I) << "," << mult(l.I) << ","
         << (l.kept ? 1 : 0) << "]";
     }
     F << "]}" << std::endl; // flush: the file can be followed while the calculation runs
   }
};

} // namespace NRG

#endif
