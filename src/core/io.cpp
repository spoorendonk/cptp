#include "core/io.h"

#include "sep/separator.h"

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
#include <utility>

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

/// The distance functions of TSPLIB 95 on coordinates (Reinelt, section 2).
enum class CoordDistance : uint8_t { Euc2d, Euc3d, Man2d, Man3d, Max2d, Max3d, Geo, Att, Ceil2d };

/// EDGE_WEIGHT_TYPE's distance function, or nothing for a type without one
/// here (EXPLICIT, XRAY1, XRAY2, SPECIAL, or one TSPLIB does not have).
std::optional<CoordDistance> coord_distance(std::string_view type) {
    static constexpr std::array<std::pair<std::string_view, CoordDistance>, 9> kTypes = {{
        {"EUC_2D", CoordDistance::Euc2d},
        {"EUC_3D", CoordDistance::Euc3d},
        {"MAN_2D", CoordDistance::Man2d},
        {"MAN_3D", CoordDistance::Man3d},
        {"MAX_2D", CoordDistance::Max2d},
        {"MAX_3D", CoordDistance::Max3d},
        {"GEO", CoordDistance::Geo},
        {"ATT", CoordDistance::Att},
        {"CEIL_2D", CoordDistance::Ceil2d},
    }};
    for (const auto& [name, distance] : kTypes) {
        if (name == type) {
            return distance;
        }
    }
    return std::nullopt;
}

/// Whether the distance function takes three coordinates.
bool three_dimensional(CoordDistance distance) {
    return distance == CoordDistance::Euc3d || distance == CoordDistance::Man3d ||
           distance == CoordDistance::Max3d;
}

/// The specification's nint, to the nearest integer with halfway cases away
/// from zero, as the TSPLIB FAQ defines it. In a double, as a coordinate's
/// distance may not fit an int.
double nint(double x) {
    return std::round(x);
}

/// A GEO coordinate DDD.MM (degrees and minutes) in radians. The degrees are
/// the truncation (int) x of the TSPLIB FAQ's code: the specification's
/// nint(x) would read 14.55, 14 degrees 55 minutes, as 15 degrees less 0.45.
double geo_radians(double x) {
    // The specification's PI, not std::numbers::pi: GEO's distances, and the
    // published optima of its instances, are of this one.
    constexpr double kPi = 3.141592;  // NOLINT(modernize-use-std-numbers)
    const double deg = std::trunc(x);
    const double min = x - deg;
    return kPi * (deg + (5.0 * min / 3.0)) / 180.0;
}

struct Point {
    double x;
    double y;
    double z;  // 0 with two coordinates
};

/// v * v, rounded to a double before it is added to anything. In a plain
/// (xd * xd) + (yd * yd) the compiler may fuse a product with the sum, which
/// skips its rounding and can move a distance off an exact half or integer:
/// 14.5 then gives 14, not 15 (F-n135-k7_a, vertices 14 and 29 from 0). The
/// volatile stops that; GCC ignores #pragma STDC FP_CONTRACT OFF.
double square(double v) {
    const volatile double product = v * v;
    return product;
}

/// The distance from a to b, as the specification computes it: a double
/// that is an integer, or not finite where it overflows.
double distance_between(CoordDistance distance, const Point& a, const Point& b) {
    const double xd = a.x - b.x;
    const double yd = a.y - b.y;
    const double zd = a.z - b.z;
    switch (distance) {
        case CoordDistance::Euc2d:
            return nint(std::sqrt(square(xd) + square(yd)));
        case CoordDistance::Euc3d:
            return nint(std::sqrt(square(xd) + square(yd) + square(zd)));
        case CoordDistance::Man2d:
            return nint(std::abs(xd) + std::abs(yd));
        case CoordDistance::Man3d:
            return nint(std::abs(xd) + std::abs(yd) + std::abs(zd));
        case CoordDistance::Max2d:
            return std::max(nint(std::abs(xd)), nint(std::abs(yd)));
        case CoordDistance::Max3d:
            return std::max({nint(std::abs(xd)), nint(std::abs(yd)), nint(std::abs(zd))});
        case CoordDistance::Geo: {
            constexpr double kRrr = 6378.388;
            const double latitude_a = geo_radians(a.x);
            const double longitude_a = geo_radians(a.y);
            const double latitude_b = geo_radians(b.x);
            const double longitude_b = geo_radians(b.y);
            const double q1 = std::cos(longitude_a - longitude_b);
            const double q2 = std::cos(latitude_a - latitude_b);
            const double q3 = std::cos(latitude_a + latitude_b);
            // (int) (RRR * acos(...) + 1.0): truncated, of a positive number.
            return std::trunc((kRrr * std::acos(0.5 * (((1.0 + q1) * q2) - ((1.0 - q1) * q3)))) +
                              1.0);
        }
        case CoordDistance::Att: {
            const double rij = std::sqrt((square(xd) + square(yd)) / 10.0);
            const double tij = nint(rij);
            return tij < rij ? tij + 1.0 : tij;
        }
        case CoordDistance::Ceil2d:
            return std::ceil(std::sqrt(square(xd) + square(yd)));
    }
    std::unreachable();
}

bool starts_with(const std::string& s, const std::string& prefix) {
    return s.starts_with(prefix);
}

/// TSPLIB's specification keywords: the keys of the "key : value" lines that
/// are read inside a data section too. Any other line there is the section's,
/// so DEPOT_SECTION still rejects one that is not an id.
constexpr std::array<std::string_view, 13> kKeywords = {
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
    "EDGE_LIMIT",
    "COST_LIMIT",
    "TRAVEL_COST_SCALE",
};

/// The keywords that define the edge resource rows and the travel cost (#243):
/// each may be given once, as a second would replace the first.
constexpr std::array<std::string_view, 3> kEdgeRowKeywords = {"EDGE_LIMIT", "COST_LIMIT",
                                                              "TRAVEL_COST_SCALE"};

/// The keywords load_tsplib uses: without its colon, such a line is an error.
constexpr std::array<std::string_view, 7> kUsedKeywords = {
    "NAME",       "DIMENSION",  "CAPACITY",         "EDGE_WEIGHT_FORMAT",
    "EDGE_LIMIT", "COST_LIMIT", "TRAVEL_COST_SCALE"};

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
    constexpr std::array<std::string_view, 9> kNames = {
        "NODECOORDSECTION",  "DEMANDSECTION",       "DEPOTSECTION",
        "EDGEWEIGHTSECTION", "NODEWEIGHTSECTION",   "PROFITSECTION",
        "NODESCORESECTION",  "EDGERESOURCESECTION", "NODEAMOUNTSECTION"};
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
/// sets failbit for it, libstdc++ does not.
std::optional<double> parse_double(const std::string& token) {
    std::istringstream iss(token);
    iss.imbue(std::locale::classic());
    double v = 0.0;
    if (!(iss >> v)) {
        const size_t digit = token.find_first_not_of("+-.");
        const bool underflow = leading_number(token) == token && digit != std::string::npos &&
                               kDigitChars.contains(token[digit]) &&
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

/// The values of an EDGE_LIMIT, COST_LIMIT or TRAVEL_COST_SCALE line: every
/// field a finite number >= 0, at least one, and exactly one unless `many`.
std::vector<double> parse_edge_row_values(const std::string& line, const std::string& key,
                                          const std::string& val, bool many) {
    const auto tokens = fields(val);
    if (tokens.empty() || (!many && tokens.size() > 1)) {
        throw std::runtime_error("TSPLIB: line \"" + line + "\" is not \"" + key + " : " +
                                 (many ? "L_1 .. L_R" : "value") + "\"");
    }
    const auto not_a_number = [&](const std::string& token) {
        return std::runtime_error("TSPLIB: line \"" + line + "\" has \"" + token +
                                  "\", not a number");
    };
    std::vector<double> values;
    values.reserve(tokens.size());
    for (const auto& token : tokens) {
        const auto v = parse_number(token);
        if (!v) {
            throw not_a_number(token);
        }
        if (*v < 0.0) {
            throw std::runtime_error("TSPLIB: line \"" + line + "\" has a negative value");
        }
        values.push_back(*v);
    }
    return values;
}

/// An EDGE_RESOURCE_SECTION line: "r SCALE f" (row r's amounts are f times the
/// distance) or "r i j l" (the amount of edge {i, j} in row r), ids 1-based.
/// The ids are checked once DIMENSION and the rows are known.
struct EdgeAmountLine {
    std::string line;
    int32_t row = 0;
    bool scale = false;
    int32_t i = 0;
    int32_t j = 0;
    double amount = 0.0;
};

EdgeAmountLine parse_edge_amount_line(const std::string& line) {
    const auto reject = [&] {
        return std::runtime_error("TSPLIB: EDGE_RESOURCE_SECTION line \"" + line +
                                  R"(" is not "r SCALE f" or "r i j amount")");
    };
    const auto tokens = fields(line);
    EdgeAmountLine out{.line = line};
    std::optional<int32_t> row;
    std::optional<double> amount;
    if (tokens.size() == 3 && tokens[1] == "SCALE") {
        row = parse_int(tokens[0]);
        amount = parse_number(tokens[2]);
        out.scale = true;
    } else if (tokens.size() == 4) {
        row = parse_int(tokens[0]);
        const auto i = parse_int(tokens[1]);
        const auto j = parse_int(tokens[2]);
        amount = parse_number(tokens[3]);
        if (!i || !j) {
            throw reject();
        }
        out.i = *i;
        out.j = *j;
    }
    if (!row || !amount) {
        throw reject();
    }
    if (*amount < 0.0) {
        throw std::runtime_error("TSPLIB: EDGE_RESOURCE_SECTION line \"" + line +
                                 "\" has a negative amount");
    }
    out.row = *row;
    out.amount = *amount;
    return out;
}

/// A NODE_AMOUNT_SECTION line "id a^1 .. a^R", every amount >= 0; the id and
/// the count are checked once DIMENSION and the rows are known.
struct NodeAmountLine {
    std::string line;
    int32_t id = 0;
    std::vector<double> amounts;
};

NodeAmountLine parse_node_amount_line(const std::string& line) {
    NodeAmountLine out{.line = line};
    out.amounts = data_numbers(line, /*has_id=*/true);
    out.id = parse_int(fields(line)[0]).value_or(0);  // data_numbers checked it is an int
    if (std::ranges::any_of(out.amounts, [](double a) { return a < 0.0; })) {
        throw std::runtime_error("TSPLIB: NODE_AMOUNT_SECTION line \"" + line +
                                 "\" has a negative amount");
    }
    return out;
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
    std::vector<Point> coords;
    // The first NODE_COORD_SECTION line with two, and with three coordinates.
    std::string two_coord_line;
    std::string three_coord_line;
    // demand_rows[k][v]; DEMAND_SECTION lines are "id d_1 .. d_m".
    std::vector<std::vector<double>> demand_rows;
    std::vector<double> profits;
    int32_t depot = 0;
    bool demand_section_used = false;
    bool depot_section_used = false;
    bool depot_read = false;
    bool edge_weight_section_used = false;
    bool profit_section_used = false;
    bool node_score_section_used = false;  // OPLib's PROFIT_SECTION
    bool node_weight_section_used = false;

    // Edge resource rows (#243): "EDGE_LIMIT : L_1 .. L_R", or OPLib's
    // "COST_LIMIT : L" for one row whose amounts are the distances.
    std::vector<double> edge_limits;
    std::optional<double> cost_limit;
    std::optional<double> travel_cost_scale;
    std::string travel_cost_scale_line;
    // NODE_SCORE_SECTION's lines and ids, checked to run 1..n in order: unlike
    // PROFIT_SECTION's, whose ids are read and dropped as before.
    std::vector<std::pair<std::string, int32_t>> node_score_ids;
    std::vector<EdgeAmountLine> edge_amount_lines;
    std::vector<NodeAmountLine> node_amount_lines;
    bool edge_resource_section_used = false;
    bool node_amount_section_used = false;
    std::vector<std::string> edge_row_keys_read;
    const auto given_twice = [](const std::string& line, const std::string& key) {
        return std::runtime_error("TSPLIB: line \"" + line + "\" gives " + key + " a second time");
    };

    std::string line;
    // Skip: in one of kSkippedSections.
    enum class Section {
        Header,
        NodeCoord,
        Demand,
        Depot,
        EdgeWeight,
        NodeWeight,
        Profit,
        NodeScore,
        EdgeResource,
        NodeAmount,
        Skip
    };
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
        if (line == "NODE_SCORE_SECTION") {
            section = Section::NodeScore;
            node_score_section_used = true;
            continue;
        }
        if (line == "EDGE_RESOURCE_SECTION") {
            section = Section::EdgeResource;
            edge_resource_section_used = true;
            continue;
        }
        if (line == "NODE_AMOUNT_SECTION") {
            section = Section::NodeAmount;
            node_amount_section_used = true;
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
                if (std::ranges::contains(kEdgeRowKeywords, key)) {
                    if (std::ranges::contains(edge_row_keys_read, key)) {
                        throw given_twice(line, key);
                    }
                    edge_row_keys_read.push_back(key);
                    auto values = parse_edge_row_values(line, key, val, key == "EDGE_LIMIT");
                    if (key == "EDGE_LIMIT") {
                        edge_limits = std::move(values);
                    } else if (key == "COST_LIMIT") {
                        cost_limit = values[0];
                    } else {
                        travel_cost_scale = values[0];
                        travel_cost_scale_line = line;
                    }
                }
                if (key == "NAME") {
                }  // stored in header map
            }
            continue;
        }

        if (section == Section::NodeCoord) {
            const auto xyz = data_numbers(line, /*has_id=*/true, 2, 3);
            coords.push_back({.x = xyz[0], .y = xyz[1], .z = xyz.size() == 3 ? xyz[2] : 0.0});
            auto& first = xyz.size() == 3 ? three_coord_line : two_coord_line;
            if (first.empty()) {
                first = line;
            }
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

        if (section == Section::NodeScore) {  // read as PROFIT_SECTION, ids kept
            profits.push_back(data_numbers(line, /*has_id=*/true, 1, 1)[0]);
            // data_numbers checked the id is an int.
            node_score_ids.emplace_back(line, parse_int(fields(line)[0]).value_or(0));
            continue;
        }

        if (section == Section::EdgeWeight) {  // no id here either (#204)
            edge_weight_matrix.push_back(data_numbers(line, /*has_id=*/false));
            continue;
        }

        if (section == Section::EdgeResource) {
            edge_amount_lines.push_back(parse_edge_amount_line(line));
            continue;
        }

        if (section == Section::NodeAmount) {
            node_amount_lines.push_back(parse_node_amount_line(line));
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
    } else if (coords.empty()) {
        throw std::runtime_error("TSPLIB: no EDGE_WEIGHT_SECTION or NODE_COORD_SECTION");
    }
    // The distances from coordinates: EUC_2D without a type, as before.
    auto distance_type = CoordDistance::Euc2d;
    if (!edge_weight_section_used) {
        const auto type = coord_distance(edge_weight_type.empty() ? "EUC_2D" : edge_weight_type);
        if (!type) {
            throw std::runtime_error(
                "TSPLIB: EDGE_WEIGHT_TYPE " + edge_weight_type +
                " is not supported with NODE_COORD_SECTION (EUC_2D, EUC_3D, MAN_2D, MAN_3D, "
                "MAX_2D, MAX_3D, GEO, ATT or CEIL_2D)");
        }
        distance_type = *type;
        // A line with the other number of coordinates: a 2-D type would drop z.
        const bool three = three_dimensional(distance_type);
        if (const auto& other = three ? two_coord_line : three_coord_line; !other.empty()) {
            const auto name = edge_weight_type.empty() ? std::string("EUC_2D (no EDGE_WEIGHT_TYPE)")
                                                       : "EDGE_WEIGHT_TYPE " + edge_weight_type;
            throw std::runtime_error("TSPLIB: NODE_COORD_SECTION line \"" + other + "\" has " +
                                     (three ? "two" : "three") + " coordinates, " + name +
                                     " takes " + (three ? "three" : "two"));
        }
    }
    // Also with explicit weights, where surplus coordinates are the demands of
    // a section whose name was not recognised.
    if (!coords.empty() && coords.size() != n) {
        throw std::runtime_error("TSPLIB: NODE_COORD_SECTION has " + std::to_string(coords.size()) +
                                 " nodes, DIMENSION is " + std::to_string(dimension));
    }
    if (depot_section_used && !depot_read) {
        throw std::runtime_error("TSPLIB: DEPOT_SECTION has no depot id");
    }
    // The profit sections in use; their values were concatenated, also when
    // two made up n together.
    std::vector<std::string> profit_sections;
    if (profit_section_used) {
        profit_sections.emplace_back("PROFIT_SECTION");
    }
    if (node_score_section_used) {
        profit_sections.emplace_back("NODE_SCORE_SECTION");
    }
    if (node_weight_section_used) {
        profit_sections.emplace_back("NODE_WEIGHT_SECTION");
    }
    if (profit_sections.size() > 1) {
        throw std::runtime_error("TSPLIB: both " + profit_sections[0] + " and " +
                                 profit_sections[1]);
    }
    if (!profit_sections.empty() && profits.size() != n) {
        throw std::runtime_error("TSPLIB: " + profit_sections[0] + " has " +
                                 std::to_string(profits.size()) + " values, DIMENSION is " +
                                 std::to_string(dimension));
    }
    for (size_t v = 0; v < node_score_ids.size(); ++v) {
        const auto& [score_line, id] = node_score_ids[v];
        if (std::cmp_not_equal(id, v + 1)) {
            throw std::runtime_error("TSPLIB: NODE_SCORE_SECTION line \"" + score_line +
                                     "\" has node id " + std::to_string(id) + ", expected " +
                                     std::to_string(v + 1));
        }
    }

    // The edge resource rows: R from EDGE_LIMIT, or one from COST_LIMIT.
    if (cost_limit && !edge_limits.empty()) {
        throw std::runtime_error("TSPLIB: both COST_LIMIT and EDGE_LIMIT");
    }
    if (cost_limit && edge_resource_section_used) {
        throw std::runtime_error(
            "TSPLIB: both COST_LIMIT and EDGE_RESOURCE_SECTION (COST_LIMIT's row is the "
            "distances)");
    }
    if (cost_limit) {
        edge_limits = {*cost_limit};
    }
    const size_t num_edge_rows = edge_limits.size();
    if (edge_resource_section_used && num_edge_rows == 0) {
        throw std::runtime_error("TSPLIB: EDGE_RESOURCE_SECTION without EDGE_LIMIT");
    }
    if (node_amount_section_used && num_edge_rows == 0) {
        throw std::runtime_error("TSPLIB: NODE_AMOUNT_SECTION without EDGE_LIMIT or COST_LIMIT");
    }
    // Node amounts: one line per node, ids 1..n in order, R amounts each.
    for (size_t v = 0; v < node_amount_lines.size(); ++v) {
        const auto& entry = node_amount_lines[v];
        if (entry.id < 1 || std::cmp_greater(entry.id, n)) {
            throw std::runtime_error("TSPLIB: NODE_AMOUNT_SECTION line \"" + entry.line +
                                     "\" has node id " + std::to_string(entry.id) +
                                     ", DIMENSION is " + std::to_string(dimension));
        }
        if (std::cmp_not_equal(entry.id, v + 1)) {
            throw std::runtime_error("TSPLIB: NODE_AMOUNT_SECTION line \"" + entry.line +
                                     "\" has node id " + std::to_string(entry.id) + ", expected " +
                                     std::to_string(v + 1));
        }
        if (entry.amounts.size() != num_edge_rows) {
            throw std::runtime_error("TSPLIB: NODE_AMOUNT_SECTION line \"" + entry.line +
                                     "\" has " + std::to_string(entry.amounts.size()) +
                                     " amounts, there are " + std::to_string(num_edge_rows) +
                                     " edge rows");
        }
    }
    if (node_amount_section_used && node_amount_lines.size() != n) {
        throw std::runtime_error("TSPLIB: NODE_AMOUNT_SECTION has " +
                                 std::to_string(node_amount_lines.size()) +
                                 " lines, DIMENSION is " + std::to_string(dimension));
    }

    // No default: no limit would be a guess, and so would 0 (#203). Before the
    // n x n matrix, as the plain TSP files this rejects can be large. A file
    // with edge rows and no demands (OPLib's) has nothing for one to limit: it
    // gets one zero-demand row with no limit.
    if (capacities.empty()) {
        if (num_edge_rows == 0 || demand_section_used) {
            throw std::runtime_error("TSPLIB: missing CAPACITY");
        }
        capacities = {sep::kInfiniteCapacity};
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
        // Between two different nodes, as GEO's is 1 from a node to itself.
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = i + 1; j < n; ++j) {
                dist[i][j] = distance_between(distance_type, coords[i], coords[j]);
                dist[j][i] = dist[i][j];
            }
        }
    }

    // Build edges: complete undirected graph (i < j)
    std::vector<Edge> edges;
    std::vector<double> edge_costs;
    edges.reserve(n * (n - 1) / 2);
    edge_costs.reserve(n * (n - 1) / 2);

    // The travel cost is the distance times TRAVEL_COST_SCALE; under COST_LIMIT
    // the distances are the limited amount alone, as in OPLib.
    const double cost_scale = travel_cost_scale.value_or(cost_limit ? 0.0 : 1.0);
    // A distance or cost that is not finite: from coordinates whose distance
    // overflows (an explicit weight is a finite number), or from a
    // TRAVEL_COST_SCALE that overflows a distance.
    const auto not_finite = [&](int32_t i, int32_t j, double distance, double cost) {
        const auto edge = "edge {" + std::to_string(i + 1) + ", " + std::to_string(j + 1) + "}";
        if (!std::isfinite(distance)) {
            return std::runtime_error("TSPLIB: NODE_COORD_SECTION gives " + edge +
                                      " the distance " + std::to_string(distance) +
                                      ", which is not finite");
        }
        return std::runtime_error("TSPLIB: line \"" + travel_cost_scale_line + "\" gives " + edge +
                                  " the cost " + std::to_string(cost) + ", which is not finite");
    };
    for (int32_t i = 0; i < dimension; ++i) {
        for (int32_t j = i + 1; j < dimension; ++j) {
            edges.push_back({i, j});
            const double cost = cost_scale * dist[i][j];
            // A finite distance with a default scale (0 or 1) gives a finite
            // cost, so travel_cost_scale_line is a line of the file there.
            if (!std::isfinite(dist[i][j]) || !std::isfinite(cost)) {
                throw not_finite(i, j, dist[i][j], cost);
            }
            edge_costs.push_back(cost);
        }
    }

    // Edge resource rows. A row is "r SCALE f" or a list of edges; an edge it
    // does not list has amount 0.
    std::vector<EdgeResourceRow> edge_rows(num_edge_rows);
    if (cost_limit) {
        // Its row is "1 SCALE 1"; no line of the file, so line stays empty.
        edge_amount_lines.push_back({.row = 1, .scale = true, .amount = 1.0});
    }
    enum class RowForm : uint8_t { None, Scale, Edges };
    std::vector<RowForm> forms(num_edge_rows, RowForm::None);
    std::vector<std::vector<bool>> listed(num_edge_rows);
    const auto edge_index = [&](size_t i, size_t j) {  // i < j, 0-based
        return (i * ((2 * n) - i - 1) / 2) + (j - i - 1);
    };
    for (const auto& entry : edge_amount_lines) {
        const auto where = entry.line.empty()
                               ? std::string("TSPLIB: COST_LIMIT ")
                               : "TSPLIB: EDGE_RESOURCE_SECTION line \"" + entry.line + "\" ";
        if (entry.row < 1 || std::cmp_greater(entry.row, num_edge_rows)) {
            throw std::runtime_error(where + "names row " + std::to_string(entry.row) +
                                     ", EDGE_LIMIT has " + std::to_string(num_edge_rows) +
                                     " values");
        }
        const auto r = static_cast<size_t>(entry.row - 1);
        auto& row = edge_rows[r];
        const auto form = entry.scale ? RowForm::Scale : RowForm::Edges;
        if (forms[r] != RowForm::None && forms[r] != form) {
            throw std::runtime_error(where + "mixes SCALE and edge lines in row " +
                                     std::to_string(entry.row));
        }
        if (entry.scale) {
            if (forms[r] == RowForm::Scale) {
                throw std::runtime_error(where + "gives row " + std::to_string(entry.row) +
                                         " a second SCALE");
            }
            forms[r] = RowForm::Scale;
            row.edge_amounts.resize(edges.size());
            for (size_t e = 0; e < edges.size(); ++e) {
                const double amount = entry.amount * dist[edges[e].tail][edges[e].head];
                if (!std::isfinite(amount) || amount < 0.0) {
                    throw std::runtime_error(
                        where + "gives edge {" + std::to_string(edges[e].tail + 1) + ", " +
                        std::to_string(edges[e].head + 1) + "} the amount " +
                        std::to_string(amount) + ", which is not finite and >= 0");
                }
                row.edge_amounts[e] = amount;
            }
            continue;
        }
        if (entry.i < 1 || entry.j < 1 || std::cmp_greater(entry.i, n) ||
            std::cmp_greater(entry.j, n)) {
            throw std::runtime_error(where + "has a node id outside 1.." +
                                     std::to_string(dimension));
        }
        if (entry.i == entry.j) {
            throw std::runtime_error(where + "names no edge: its two nodes are the same");
        }
        if (forms[r] == RowForm::None) {
            forms[r] = RowForm::Edges;
            row.edge_amounts.assign(edges.size(), 0.0);
            listed[r].assign(edges.size(), false);
        }
        const auto lo = static_cast<size_t>(std::min(entry.i, entry.j) - 1);
        const auto hi = static_cast<size_t>(std::max(entry.i, entry.j) - 1);
        const size_t e = edge_index(lo, hi);
        if (listed[r][e]) {
            throw std::runtime_error(where + "repeats edge {" + std::to_string(lo + 1) + ", " +
                                     std::to_string(hi + 1) + "} of row " +
                                     std::to_string(entry.row));
        }
        listed[r][e] = true;
        row.edge_amounts[e] = entry.amount;
    }
    for (size_t r = 0; r < num_edge_rows; ++r) {
        if (forms[r] == RowForm::None) {
            throw std::runtime_error("TSPLIB: EDGE_RESOURCE_SECTION has no line for row " +
                                     std::to_string(r + 1) + " (a row of node amounts only is \"" +
                                     std::to_string(r + 1) + " SCALE 0\")");
        }
        edge_rows[r].limit = edge_limits[r];
        if (node_amount_section_used) {
            edge_rows[r].node_amounts.resize(n);
            for (size_t v = 0; v < n; ++v) {
                edge_rows[r].node_amounts[v] = node_amount_lines[v].amounts[r];
            }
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
    // PROFIT_SECTION and NODE_SCORE_SECTION values are already positive
    // profits — no negation needed.
    if (node_weight_section_used) {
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
               std::move(capacities), depot, depot, std::move(edge_rows));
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
