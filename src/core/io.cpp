#include "core/io.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <locale>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <unordered_map>

namespace cptp::io {

namespace {

/// Trim whitespace from both ends.
std::string trim(const std::string& s) {
    auto start = s.find_first_not_of(" \t\n\v\f\r");
    if (start == std::string::npos) {
        return "";
    }
    auto end = s.find_last_not_of(" \t\n\v\f\r");
    return s.substr(start, end - start + 1);
}

/// Euclidean distance rounded to integer.
double euc2d(double x1, double y1, double x2, double y2) {
    double dx = x1 - x2;
    double dy = y1 - y2;
    return std::round(std::sqrt(dx * dx + dy * dy));
}

bool starts_with(const std::string& s, const std::string& prefix) {
    return s.starts_with(prefix);
}

/// TSPLIB's specification keywords: the keys of the "key : value" lines that
/// are read inside a data section too. Any other line there is the section's,
/// so DEPOT_SECTION still rejects one that is not an id.
constexpr std::array<std::string_view, 10> kKeywords = {
    "NAME",
    "TYPE",
    "COMMENT",
    "DIMENSION",
    "CAPACITY",
    "EDGE_WEIGHT_TYPE",
    "EDGE_WEIGHT_FORMAT",
    "EDGE_DATA_FORMAT",
    "NODE_COORD_TYPE",
    "DISPLAY_DATA_TYPE",
};

/// The keywords load_tsplib uses: without its colon, such a line is an error.
constexpr std::array<std::string_view, 4> kUsedKeywords = {"NAME", "DIMENSION", "CAPACITY",
                                                           "EDGE_WEIGHT_FORMAT"};

/// The line's leading identifier ("CAPACITY" of "CAPACITY=100"). ASCII only:
/// isalnum follows the host's locale, where a byte of a no-break space after a
/// section name can be a letter (#204).
std::string_view leading_word(std::string_view line) {
    constexpr std::string_view kWordChars =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_";
    return line.substr(0, line.find_first_not_of(kWordChars));
}

/// The line before its first ':', trimmed; empty without a ':'.
std::string line_key(const std::string& line) {
    const auto pos = line.find(':');
    return pos == std::string::npos ? "" : trim(line.substr(0, pos));
}

/// "X_SECTION :" read as "X_SECTION" (#202). A section name with anything else
/// after it is an error: the line would not start its section, and the data
/// would be dropped (#204).
std::string drop_section_colon(const std::string& line) {
    const auto word = leading_word(line);
    if (!word.ends_with("_SECTION")) {
        return line;
    }
    const auto rest = trim(line.substr(word.size()));
    if (!rest.empty() && rest != ":") {
        throw std::runtime_error("TSPLIB: section line \"" + line + "\" has text after its name");
    }
    return std::string(word);
}

/// A keyword load_tsplib uses, but not as "key : value": it would be dropped.
void require_colon(const std::string& line) {
    const auto word = leading_word(line);
    if (std::ranges::contains(kUsedKeywords, word) && line_key(line) != word) {
        throw std::runtime_error("TSPLIB: line \"" + line + "\" is not \"" + std::string(word) +
                                 " : value\"");
    }
}

/// The sections of TSPLIB 95 that load_tsplib does not use: they are skipped
/// with their data. Any other unknown section is an error, as a misspelt
/// "DEMAMD_SECTION" cannot be told from a real name (#207).
constexpr std::array<std::string_view, 4> kSkippedSections = {
    "DISPLAY_DATA_SECTION", "EDGE_DATA_SECTION", "FIXED_EDGES_SECTION", "TOUR_SECTION"};

// Character classes as byte sets, ASCII only: isalpha, isspace and toupper
// follow the host's locale (see leading_word).
constexpr std::string_view kDigitChars = "0123456789";
constexpr std::string_view kAlnumChars =
    "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";
constexpr std::string_view kSpaceChars = " \t\n\v\f\r";

/// Whether the line's key (the whole line without a ':') names a data section
/// in any spelling or place: "# DEMAND_SECTION", "demand section 1 0",
/// "DEMAND_SECTIONS". Outside a data section such a line is an error: it would
/// not start its section, and the data would be dropped (#207).
bool names_data_section(std::string_view line) {
    std::string key;
    for (const char c : line.substr(0, line.find(':'))) {
        if (c >= 'a' && c <= 'z') {
            key += static_cast<char>(c - 'a' + 'A');
        } else if (kAlnumChars.contains(c)) {
            key += c;
        }
    }
    constexpr std::array<std::string_view, 6> kNames = {"NODECOORDSECTION",  "DEMANDSECTION",
                                                        "DEPOTSECTION",      "EDGEWEIGHTSECTION",
                                                        "NODEWEIGHTSECTION", "PROFITSECTION"};
    return std::ranges::any_of(kNames, [&](std::string_view name) { return key.contains(name); });
}

/// The whole token as an int32, or nothing (not an int, or out of range).
std::optional<int32_t> parse_int(const std::string& token) {
    int32_t v = 0;
    const char* begin = token.data();
    const char* end = begin + token.size();
    if (begin != end && *begin == '+') {
        ++begin;  // from_chars takes no '+'; operator>> did
        if (begin != end && *begin == '-') {
            return std::nullopt;  // "+-1"
        }
    }
    auto [ptr, ec] = std::from_chars(begin, end, v);
    if (ec != std::errc{} || ptr != end) {
        return std::nullopt;
    }
    return v;
}

/// The decimal number s starts with (optional sign, digits, fraction and
/// exponent): "1e18" of "1e18kg", "0" of "0xFF". Scanned here because libc++
/// and libstdc++ disagree on where operator>> ends one that letters follow.
std::string_view leading_number(std::string_view s) {
    constexpr std::string_view kDigits = "0123456789";
    const auto skip_digits = [&](size_t i) {
        return std::min(s.find_first_not_of(kDigits, i), s.size());
    };
    size_t i = skip_digits(s.starts_with('+') || s.starts_with('-') ? 1 : 0);
    if (i < s.size() && s[i] == '.') {
        i = skip_digits(i + 1);
    }
    if (i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
        const size_t sign = i + 1;
        const bool has_sign = sign < s.size() && (s[sign] == '+' || s[sign] == '-');
        const size_t digits = sign + (has_sign ? 1 : 0);
        if (const size_t end = skip_digits(digits); end > digits) {
            i = end;
        }
    }
    return s.substr(0, i);
}

/// The whole token as a finite double, or nothing. Read as operator>> reads
/// one, in the classic locale: strtod would follow a host's setlocale. A number
/// too small for a normal double is its nearest double ("1e-400" is 0): libc++
/// sets failbit for it, libstdc++ does not. Only of a short token, as a failed
/// read of a long one may have seen a part of it.
std::optional<double> parse_double(const std::string& token) {
    constexpr size_t kMaxUnderflow = 39;
    std::istringstream iss(token);
    iss.imbue(std::locale::classic());
    double v = 0.0;
    if (!(iss >> v)) {
        const size_t digit = token.find_first_not_of("+-.");
        const bool underflow = token.size() <= kMaxUnderflow && leading_number(token) == token &&
                               digit != std::string::npos && kDigitChars.contains(token[digit]) &&
                               std::abs(v) < std::numeric_limits<double>::min();
        if (!underflow) {
            return std::nullopt;
        }
    }
    if (!iss.eof() || !std::isfinite(v)) {
        return std::nullopt;
    }
    return v;
}

/// Whether the line looks like data: it starts with a number, after signs and
/// punctuation, that no word follows ("1 0", "1, 0", "-1 : 5", but not
/// "3 vehicles"). In the header it belongs to no section that is open.
bool looks_like_data(std::string_view line) {
    const auto first = line.find_first_of(kAlnumChars);
    if (first == std::string_view::npos || !kDigitChars.contains(line[first])) {
        return false;
    }
    const auto rest = line.substr(first + leading_number(line.substr(first)).size());
    const auto next = rest.find_first_of(kAlnumChars);
    return next == std::string_view::npos || kDigitChars.contains(rest[next]);
}

/// The line's fields, split at ASCII white space.
std::vector<std::string> fields(std::string_view line) {
    std::vector<std::string> out;
    size_t begin = line.find_first_not_of(kSpaceChars);
    while (begin != std::string_view::npos) {
        const size_t end = std::min(line.find_first_of(kSpaceChars, begin), line.size());
        out.emplace_back(line.substr(begin, end - begin));
        begin = line.find_first_not_of(kSpaceChars, end);
    }
    return out;
}

/// The whole token as a number of a data section, or nothing. A decimal number
/// only, so that hexadecimal is refused whatever the standard library.
std::optional<double> parse_number(const std::string& token) {
    if (leading_number(token) != token) {
        return std::nullopt;
    }
    // Most are integers, and a stream per token is slow; "-0" keeps its sign.
    if (const auto i = parse_int(token); i && *i != 0) {
        return *i;
    }
    return parse_double(token);
}

/// The numbers of a data section's line, read to its end: a field that is not a
/// number is an error ("1, 0" loaded its id as the weight, #207), and so is a
/// line with none. With an id the first field is an int, which is not returned;
/// `least` to `most` numbers must follow (any number from 1 on when `most` is 0).
std::vector<double> data_numbers(const std::string& line, bool has_id, size_t least = 1,
                                 size_t most = 0) {
    const auto reject = [&] {
        return std::runtime_error("TSPLIB: line \"" + line + "\" is not a keyword or data");
    };
    const auto tokens = fields(line);
    const size_t first = has_id ? 1 : 0;
    if (tokens.size() < first + least || (has_id && !parse_int(tokens[0])) ||
        (most != 0 && tokens.size() > first + most)) {
        throw reject();
    }
    std::vector<double> numbers;
    numbers.reserve(tokens.size() - first);
    for (size_t i = first; i < tokens.size(); ++i) {
        const auto v = parse_number(tokens[i]);
        if (!v) {
            throw reject();
        }
        numbers.push_back(*v);
    }
    return numbers;
}

/// Whether every field of the line is a number, as in each of kSkippedSections.
/// Any other line ends a skipped section, so a heading in whatever script or
/// with a number before it ("2. DEMANDS") does not hide the data after it.
bool all_numbers(std::string_view line) {
    return std::ranges::all_of(
        fields(line), [](const std::string& field) { return parse_number(field).has_value(); });
}

/// Drops a UTF-8 byte order mark, which Windows editors write before the first
/// line.
void strip_bom(std::string& line) {
    if (line.starts_with("\xEF\xBB\xBF")) {
        line.erase(0, 3);
    }
}

/// The CAPACITY line's leading integers, one per capacity row. Reading stops at
/// the first character that is not part of one, so trailing text such as
/// "100 (vehicles)" is ignored and "100.5" is 100; but a number outside 0 to
/// the int32 maximum, also as a decimal or with an exponent ("1e18"), is an
/// error: it would drop its row and those after it, or be cut to 1 (#206).
std::vector<double> parse_capacities(std::string_view val) {
    constexpr int32_t kMax = std::numeric_limits<int32_t>::max();
    std::vector<double> capacities;
    while (true) {
        val.remove_prefix(std::min(val.find_first_not_of(kSpaceChars), val.size()));
        // from_chars takes no '+'; operator>> did. "+-1" is no number.
        const std::string_view digits = val.substr(val.starts_with('+') ? 1 : 0);
        int32_t q = 0;
        const char* const begin = digits.data();
        const auto [ptr, ec] = std::from_chars(begin, begin + digits.size(), q);
        if (ec == std::errc::invalid_argument || val.starts_with("+-")) {
            break;
        }
        // The number as written, which the integer read cuts short. One that
        // overflows a double is left at the largest, so failbit is not read.
        const std::string number(leading_number(val));
        std::istringstream iss(number);
        iss.imbue(std::locale::classic());
        double written = 0.0;
        iss >> written;
        if (q < 0 || written < 0.0) {
            throw std::runtime_error("TSPLIB: CAPACITY must be non-negative");
        }
        if (ec == std::errc::result_out_of_range || written > kMax) {
            throw std::runtime_error("TSPLIB: CAPACITY value \"" + number +
                                     "\" is out of range (an integer of at most " +
                                     std::to_string(kMax) + ")");
        }
        capacities.push_back(static_cast<double>(q));
        val.remove_prefix(static_cast<size_t>(ptr - val.data()));
    }
    if (capacities.empty()) {
        throw std::runtime_error("TSPLIB: CAPACITY has no value");
    }
    return capacities;
}

/// Detect format by peeking at file content.
/// TSPLIB files typically start with "NAME" or have keywords like "TYPE",
/// "DIMENSION", etc. Numeric files start with numeric data.
bool is_tsplib_format(const std::filesystem::path& path) {
    std::ifstream f(path);
    std::string line;
    bool first_line = true;
    while (std::getline(f, line)) {
        if (first_line) {
            strip_bom(line);
            first_line = false;
        }
        line = trim(line);
        if (line.empty()) {
            continue;
        }
        // TSPLIB/SPPCC files have keyword : value lines
        if (starts_with(line, "NAME") || starts_with(line, "COMMENT") ||
            starts_with(line, "TYPE") || starts_with(line, "DIMENSION")) {
            return true;
        }
        // If first non-empty line is numeric, assume numeric format
        return false;
    }
    return false;
}

}  // namespace

Problem load(const std::filesystem::path& path) {
    if (!std::filesystem::exists(path)) {
        throw std::runtime_error("File not found: " + path.string());
    }

    auto ext = path.extension().string();
    std::ranges::transform(ext, ext.begin(), ::tolower);

    if (ext == ".vrp" || ext == ".tsp" || ext == ".sppcc") {
        return load_tsplib(path);
    }

    // Auto-detect
    if (is_tsplib_format(path)) {
        return load_tsplib(path);
    }
    return load_numeric(path);
}

Problem load_tsplib(const std::filesystem::path& path) {
    std::ifstream f(path);
    if (!f.is_open()) {
        throw std::runtime_error("Cannot open: " + path.string());
    }

    std::unordered_map<std::string, std::string> header;
    int32_t dimension = 0;
    // One value per capacity row: "CAPACITY : Q_1 .. Q_m".
    std::vector<double> capacities;
    std::string edge_weight_type;

    // Coordinate, demand, and profit data
    std::vector<double> x_coords;
    std::vector<double> y_coords;
    // demand_rows[k][v]; DEMAND_SECTION lines are "id d_1 .. d_m".
    std::vector<std::vector<double>> demand_rows;
    std::vector<double> profits;
    int32_t depot = 0;
    bool demand_section_used = false;
    bool depot_section_used = false;
    bool depot_read = false;
    bool edge_weight_section_used = false;
    bool three_coords = false;  // a NODE_COORD_SECTION line with x, y and z
    bool profit_section_used = false;
    bool node_weight_section_used = false;

    std::string line;
    // Skip: in one of kSkippedSections.
    enum class Section { Header, NodeCoord, Demand, Depot, EdgeWeight, NodeWeight, Profit, Skip };
    auto section = Section::Header;
    std::vector<std::vector<double>> edge_weight_matrix;

    bool first_line = true;
    while (std::getline(f, line)) {
        if (first_line) {
            strip_bom(line);
            first_line = false;
        }
        line = trim(line);
        if (line.empty()) {
            continue;
        }

        line = drop_section_colon(line);
        require_colon(line);
        if (line == "NODE_COORD_SECTION") {
            section = Section::NodeCoord;
            continue;
        }
        if (line == "DEMAND_SECTION") {
            section = Section::Demand;
            demand_section_used = true;
            continue;
        }
        if (line == "DEPOT_SECTION") {
            section = Section::Depot;
            depot_section_used = true;
            continue;
        }
        if (line == "EDGE_WEIGHT_SECTION") {
            section = Section::EdgeWeight;
            edge_weight_section_used = true;
            continue;
        }
        if (line == "NODE_WEIGHT_SECTION") {
            section = Section::NodeWeight;
            node_weight_section_used = true;
            continue;
        }
        if (line == "PROFIT_SECTION") {
            section = Section::Profit;
            profit_section_used = true;
            continue;
        }
        if (line == "EOF") {
            break;
        }
        if (line.ends_with("_SECTION") && leading_word(line) == line) {
            // A skipped section ends the current one, so its data is not read as
            // weights or coordinates (#134).
            if (!std::ranges::contains(kSkippedSections, line)) {
                throw std::runtime_error("TSPLIB: unknown section \"" + line + "\"");
            }
            section = Section::Skip;
            continue;
        }

        const bool keyword = std::ranges::contains(kKeywords, line_key(line));
        if (!keyword && (section == Section::Header || section == Section::Skip)) {
            if (names_data_section(line)) {
                throw std::runtime_error("TSPLIB: line \"" + line +
                                         "\" names a section, but is not its section line");
            }
            if (section == Section::Skip) {
                if (all_numbers(line)) {
                    continue;  // its data
                }
                section = Section::Header;
            }
            // The data of a section whose name was not recognised (#207).
            if (looks_like_data(line)) {
                throw std::runtime_error("TSPLIB: line \"" + line + "\" is data outside a section");
            }
        }

        // A keyword line is read in every section, which goes on after it: a
        // CAPACITY behind the profits was dropped by their numeric read (#200).
        if (keyword || section == Section::Header) {
            auto pos = line.find(':');
            if (pos != std::string::npos) {
                auto key = trim(line.substr(0, pos));
                auto val = trim(line.substr(pos + 1));
                header[key] = val;
                if (key == "DIMENSION") {
                    dimension = std::stoi(val);
                    if (dimension <= 0) {
                        throw std::runtime_error("TSPLIB: DIMENSION must be positive");
                    }
                }
                if (key == "CAPACITY") {
                    capacities = parse_capacities(val);
                }
                if (key == "EDGE_WEIGHT_TYPE") {
                    edge_weight_type = val;
                }
                if (key == "NAME") {
                }  // stored in header map
            }
            continue;
        }

        if (section == Section::NodeCoord) {
            const auto xy = data_numbers(line, /*has_id=*/true, 2, 3);
            x_coords.push_back(xy[0]);
            y_coords.push_back(xy[1]);
            three_coords = three_coords || xy.size() == 3;
            continue;
        }

        if (section == Section::Demand) {
            const auto row = data_numbers(line, /*has_id=*/true);
            if (demand_rows.empty()) {
                demand_rows.resize(row.size());
            } else if (row.size() != demand_rows.size()) {
                throw std::runtime_error(
                    "TSPLIB: DEMAND_SECTION lines have different numbers of "
                    "demand columns");
            }
            for (size_t k = 0; k < row.size(); ++k) {
                demand_rows[k].push_back(row[k]);
            }
            continue;
        }

        if (section == Section::Depot) {
            int d;
            std::istringstream iss(line);
            iss.imbue(std::locale::classic());  // "1.000" is no id 1000 in a host's locale
            if (std::string extra; !(iss >> d) || (iss >> extra)) {
                throw std::runtime_error("TSPLIB: DEPOT_SECTION line \"" + line +
                                         "\" is not an int id");
            }
            if (d >= 1) {
                depot = d - 1;  // TSPLIB is 1-indexed
                depot_read = true;
            } else if (d == -1) {
                // -1 terminates the section; what follows is not depot ids
                // (an unknown section's data, for one), so go back to header.
                section = Section::Header;
            } else {
                throw std::runtime_error("TSPLIB: DEPOT_SECTION id must be at least 1");
            }
            continue;
        }

        if (section == Section::NodeWeight) {
            // NODE_WEIGHT_SECTION: all N values on one (or more) lines.
            // Depot has large positive value; customers have negative values
            // (representing negative of profit). No id is read (#204).
            const auto weights = data_numbers(line, /*has_id=*/false);
            profits.insert(profits.end(), weights.begin(), weights.end());
            // If we've read all weights, switch back to header
            if (dimension > 0 && static_cast<int>(profits.size()) >= dimension) {
                section = Section::Header;
            }
            continue;
        }

        if (section == Section::Profit) {
            // PROFIT_SECTION: id profit (1-indexed, like DEMAND_SECTION)
            profits.push_back(data_numbers(line, /*has_id=*/true, 1, 1)[0]);
            continue;
        }

        if (section == Section::EdgeWeight) {  // no id here either (#204)
            edge_weight_matrix.push_back(data_numbers(line, /*has_id=*/false));
            continue;
        }
    }

    if (dimension == 0) {
        throw std::runtime_error("TSPLIB: missing DIMENSION");
    }

    // Nothing is sized by DIMENSION until the data sections have shown that
    // many entries (#134): a header alone allocates nothing.
    const auto n = static_cast<size_t>(dimension);
    std::vector<double> flat;
    std::string format;
    // A named section without data: its data was dropped, or is elsewhere. An
    // empty EDGE_WEIGHT_SECTION loaded the Euclidean costs (#207).
    if (edge_weight_section_used) {
        format =
            header.contains("EDGE_WEIGHT_FORMAT") ? header["EDGE_WEIGHT_FORMAT"] : "FULL_MATRIX";
        for (const auto& row : edge_weight_matrix) {
            flat.insert(flat.end(), row.begin(), row.end());
        }
        size_t needed = 0;
        if (format == "FULL_MATRIX") {
            needed = n * n;
        } else if (format == "LOWER_DIAG_ROW") {
            needed = n * (n + 1) / 2;
        } else if (format == "LOWER_ROW") {  // without the diagonal
            needed = n * (n - 1) / 2;
        } else {
            throw std::runtime_error("TSPLIB: EDGE_WEIGHT_FORMAT " + format + " is not supported");
        }
        if (flat.size() != needed) {
            throw std::runtime_error("TSPLIB: EDGE_WEIGHT_SECTION has " +
                                     std::to_string(flat.size()) + " weights, " + format +
                                     " with DIMENSION " + std::to_string(dimension) + " needs " +
                                     std::to_string(needed));
        }
    } else if (x_coords.empty()) {
        throw std::runtime_error("TSPLIB: no EDGE_WEIGHT_SECTION or NODE_COORD_SECTION");
    } else if (three_coords) {
        throw std::runtime_error(
            "TSPLIB: three coordinates in NODE_COORD_SECTION need an EDGE_WEIGHT_SECTION");
    }
    // Also with explicit weights, where surplus coordinates are the demands of
    // a section whose name was not recognised.
    if (!x_coords.empty() && x_coords.size() != n) {
        throw std::runtime_error("TSPLIB: NODE_COORD_SECTION has " +
                                 std::to_string(x_coords.size()) + " nodes, DIMENSION is " +
                                 std::to_string(dimension));
    }
    if (depot_section_used && !depot_read) {
        throw std::runtime_error("TSPLIB: DEPOT_SECTION has no depot id");
    }
    if (profit_section_used && node_weight_section_used) {
        throw std::runtime_error("TSPLIB: both PROFIT_SECTION and NODE_WEIGHT_SECTION");
    }
    if ((profit_section_used || node_weight_section_used) && profits.size() != n) {
        throw std::runtime_error(
            "TSPLIB: " +
            std::string(profit_section_used ? "PROFIT_SECTION" : "NODE_WEIGHT_SECTION") + " has " +
            std::to_string(profits.size()) + " values, DIMENSION is " + std::to_string(dimension));
    }

    // No default: no limit would be a guess, and so would 0 (#203). Before the
    // n x n matrix, as the plain TSP files this rejects can be large.
    if (capacities.empty()) {
        throw std::runtime_error("TSPLIB: missing CAPACITY");
    }

    // Build distance matrix
    std::vector<std::vector<double>> dist(n, std::vector<double>(n, 0.0));
    if (format == "FULL_MATRIX") {
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                dist[i][j] = flat[(i * n) + j];
            }
        }
    } else if (!format.empty()) {  // LOWER_DIAG_ROW, or LOWER_ROW without j == i
        const size_t diagonal = format == "LOWER_DIAG_ROW" ? 1 : 0;
        size_t k = 0;
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < i + diagonal; ++j) {
                dist[i][j] = flat[k];
                dist[j][i] = flat[k];
                ++k;
            }
        }
    } else {
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                dist[i][j] = euc2d(x_coords[i], y_coords[i], x_coords[j], y_coords[j]);
            }
        }
    }

    // Build edges: complete undirected graph (i < j)
    std::vector<Edge> edges;
    std::vector<double> edge_costs;
    edges.reserve(n * (n - 1) / 2);
    edge_costs.reserve(n * (n - 1) / 2);

    for (int32_t i = 0; i < dimension; ++i) {
        for (int32_t j = i + 1; j < dimension; ++j) {
            edges.push_back({i, j});
            edge_costs.push_back(dist[i][j]);
        }
    }

    // Default demands if not provided.
    if (demand_rows.empty()) {
        if (demand_section_used) {
            throw std::runtime_error("TSPLIB: DEMAND_SECTION must have DIMENSION lines");
        }
        demand_rows.assign(capacities.size(), std::vector<double>(dimension, 0.0));
    }
    if (demand_rows.size() != capacities.size()) {
        throw std::runtime_error("TSPLIB: CAPACITY has " + std::to_string(capacities.size()) +
                                 " values but DEMAND_SECTION has " +
                                 std::to_string(demand_rows.size()) + " demand columns");
    }
    for (const auto& row : demand_rows) {
        if (row.size() != static_cast<size_t>(dimension)) {
            throw std::runtime_error("TSPLIB: DEMAND_SECTION must have DIMENSION lines");
        }
    }
    // If profits were read from NODE_WEIGHT_SECTION, convert:
    // node weights are costs (positive = cost, negative = profit).
    // profit = -node_weight for all nodes, including depot.
    // Depot's y variable is fixed to 1, so its profit acts as a constant offset.
    // PROFIT_SECTION values are already positive profits — no negation needed.
    if (!profits.empty() && !profit_section_used) {
        for (int i = 0; i < dimension; ++i) {
            profits[i] = -profits[i];  // negate: negative weight → positive profit
        }
    }
    if (profits.empty()) {
        profits.assign(dimension, 0.0);
    }
    // Depot gets demand 0. A negative (or NaN) one is kept for Problem::build
    // to reject, as it rejects one on any other node (#95).
    for (auto& row : demand_rows) {
        if (row.size() > static_cast<size_t>(depot) && row[depot] >= 0.0) {
            row[depot] = 0.0;
        }
    }

    Problem prob;
    prob.name = header.contains("NAME") ? header["NAME"] : path.stem().string();
    prob.build(dimension, edges, std::move(edge_costs), std::move(profits), std::move(demand_rows),
               std::move(capacities), depot, depot);
    return prob;
}

Problem load_numeric(const std::filesystem::path& path) {
    std::ifstream f(path);
    if (!f.is_open()) {
        throw std::runtime_error("Cannot open: " + path.string());
    }

    // Numeric format:
    // Line 1: num_nodes num_arcs [m]       (m capacity rows, default 1)
    // Next num_nodes lines: node_id profit demand_1 .. demand_m
    // Next num_arcs lines: tail head cost (directed arcs)
    // Then (optional; required if m > 1): capacity_1 .. capacity_m, one line
    // Then (optional): source target, one line, and nothing after it

    // The file is read by line, each line split into fields that are parsed
    // whole: a line with the wrong number of fields, or a field that is not
    // wholly a number, is an error, instead of shifting every later field.
    // The next non-blank line; blank is no field for >>.
    const auto next_line = [&f](std::string& line) {
        while (std::getline(f, line)) {
            std::istringstream iss(line);
            if (std::string field; iss >> field) {
                return true;
            }
        }
        return false;
    };
    const auto fields = [](const std::string& line) {
        std::istringstream iss(line);
        std::vector<std::string> out;
        for (std::string token; iss >> token;) {
            out.push_back(token);
        }
        return out;
    };

    int32_t num_nodes = 0;
    int32_t num_arcs = 0;
    int32_t num_rows = 1;
    std::string line;
    {
        const auto bad_first = [] {
            return std::runtime_error(R"(numeric: first line must be "num_nodes num_arcs [m]")");
        };
        if (!next_line(line)) {
            throw bad_first();
        }
        const auto tokens = fields(line);
        if (tokens.size() < 2 || tokens.size() > 3) {
            throw bad_first();
        }
        const auto n = parse_int(tokens[0]);
        const auto a = parse_int(tokens[1]);
        if (!n || !a) {
            throw bad_first();
        }
        // #133: a negative count threw length_error from a vector, or loaded
        // as "no arcs".
        if (*n < 0 || *a < 0) {
            throw std::runtime_error("numeric: num_nodes and num_arcs must not be negative");
        }
        num_nodes = *n;
        num_arcs = *a;
        // #132: a failed >> read "3 6 x" as m absent, and "3 6 2.5" as m = 2.
        if (tokens.size() == 3) {
            const auto rows = parse_int(tokens[2]);
            if (!rows || *rows < 1) {
                throw std::runtime_error("numeric: the number of capacity rows \"" + tokens[2] +
                                         "\" is not a positive int");
            }
            num_rows = *rows;
        }
    }

    // Nothing is sized by a header count before the lines it counts are read
    // (#133: "3 6 1000000000" allocated a billion demand rows up front), so
    // the vectors grow line by line, and the m demand rows are laid out only
    // once the capacity line has shown m fields.
    std::vector<double> profits;
    std::vector<double> node_demands;  // node-major: node i's m demands

    // One node per line, exactly 2 + m fields (#132: an extra or missing
    // column shifted every later field).
    for (int32_t i = 0; i < num_nodes; ++i) {
        const auto tokens = next_line(line) ? fields(line) : std::vector<std::string>{};
        if (std::ssize(tokens) != 2 + int64_t{num_rows}) {
            throw std::runtime_error("numeric: expected " + std::to_string(num_nodes) +
                                     R"( node lines of "id profit" and )" +
                                     std::to_string(num_rows) + " demands");
        }
        if (!parse_int(tokens[0])) {
            throw std::runtime_error("numeric: the node id \"" + tokens[0] + "\" is not an int");
        }
        for (int32_t k = 0; k <= num_rows; ++k) {
            const auto& token = tokens[k + 1];
            const auto value = parse_double(token);
            if (!value) {
                throw std::runtime_error("numeric: the node field \"" + token +
                                         "\" is not a number");
            }
            if (k == 0) {
                profits.push_back(*value);
            } else {
                node_demands.push_back(*value);
            }
        }
    }

    // Read directed arcs, convert to undirected edges (keep only i < j)
    std::vector<Edge> edges;
    std::vector<double> edge_costs;

    // One arc per line, exactly three fields: read by line, so a short arc
    // list fails here instead of taking the capacity or "s t" line as an arc.
    const auto bad_arcs = [num_arcs] {
        return std::runtime_error("numeric: expected " + std::to_string(num_arcs) +
                                  " arc lines of \"tail head cost\"");
    };
    std::string arc_line;
    for (int32_t i = 0; i < num_arcs; ++i) {
        if (!next_line(arc_line)) {
            throw bad_arcs();
        }
        const auto tokens = fields(arc_line);
        if (tokens.size() != 3) {
            throw bad_arcs();
        }
        const auto tail = parse_int(tokens[0]);
        const auto head = parse_int(tokens[1]);
        const auto cost = parse_double(tokens[2]);
        if (!tail || !head || !cost) {
            throw bad_arcs();
        }
        if (*tail < *head) {
            edges.push_back({*tail, *head});
            edge_costs.push_back(*cost);
        }
    }

    // The optional tail is read by line, as the arcs are: the capacity line,
    // then the "s t" line, then nothing. The format is untagged, so a line
    // with the wrong number of fields, or a line after "s t", is an error:
    // otherwise an arc line beyond num_arcs would be read as the capacity
    // and "s t" lines, and the real ones ignored (#131). Each field is parsed
    // whole, so one that is not wholly a number is an error too (#130).
    // Known limits: a line with exactly m fields in place of a missing
    // capacity line still reads as the m capacities: an extra arc line with
    // m = 3 and no "s t" line, or an "s t" line with m = 2.
    std::vector<double> capacities{1e18};  // m = 1 with no capacity line
    if (next_line(line)) {
        std::vector<double> values;
        for (const auto& token : fields(line)) {
            const auto q = parse_double(token);
            if (!q) {
                throw std::runtime_error("numeric: the capacity \"" + token + "\" is not a number");
            }
            values.push_back(*q);
        }
        if (std::ssize(values) != num_rows) {
            throw std::runtime_error("numeric: expected " + std::to_string(num_rows) +
                                     " capacities on one line, found " +
                                     std::to_string(values.size()));
        }
        capacities = std::move(values);
    } else if (num_rows > 1) {
        // With m > 1 the capacity line is required, so a file that ends
        // after the arcs leaves no row unlimited by mistake.
        throw std::runtime_error("numeric: expected " + std::to_string(num_rows) + " capacities");
    }  // m = 1 without a capacity line: row 0 has no limit

    std::vector<std::vector<double>> demand_rows(num_rows, std::vector<double>(num_nodes));
    for (int32_t i = 0; i < num_nodes; ++i) {
        for (int32_t k = 0; k < num_rows; ++k) {
            demand_rows[k][i] = node_demands[(static_cast<size_t>(i) * num_rows) + k];
        }
    }

    // Optionally read source and target nodes (default: 0 0 = tour)
    int32_t source = 0;
    int32_t target = 0;
    if (next_line(line)) {
        const auto tokens = fields(line);
        const auto s = parse_int(tokens[0]);
        if (!s) {
            throw std::runtime_error("numeric: the source \"" + tokens[0] + "\" is not an int");
        }
        if (tokens.size() < 2) {
            throw std::runtime_error("numeric: expected \"source target\", found a source only");
        }
        const auto t = parse_int(tokens[1]);
        if (!t) {
            throw std::runtime_error("numeric: the target \"" + tokens[1] + "\" is not an int");
        }
        if (tokens.size() > 2) {
            throw std::runtime_error("numeric: expected \"source target\", found " +
                                     std::to_string(tokens.size()) + " fields");
        }
        source = *s;
        target = *t;
    }
    if (next_line(line)) {
        throw std::runtime_error(R"(numeric: unexpected line after "source target": ")" +
                                 trim(line) + "\"");
    }

    Problem prob;
    prob.name = path.stem().string();
    prob.build(num_nodes, edges, std::move(edge_costs), std::move(profits), std::move(demand_rows),
               std::move(capacities), source, target);
    return prob;
}

}  // namespace cptp::io
