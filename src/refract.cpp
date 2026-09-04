#include <algorithm>
#include <cctype>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

using i64 = std::int64_t;

constexpr std::string_view kVersion = "refract 0.3.0";

[[noreturn]] void fail(const std::string& message) {
    throw std::runtime_error(message);
}

bool starts_with(std::string_view value, std::string_view prefix) {
    return value.size() >= prefix.size() && value.substr(0, prefix.size()) == prefix;
}

template <typename T>
T parse_integer(std::string_view text, const std::string& label) {
    T value = 0;
    const char* begin = text.data();
    const char* end = text.data() + text.size();
    auto [ptr, ec] = std::from_chars(begin, end, value);
    if (ec != std::errc() || ptr != end) {
        fail("failed to parse " + label + " from '" + std::string(text) + "'");
    }
    return value;
}

double parse_double(const std::string& text, const std::string& label) {
    char* end = nullptr;
    const double value = std::strtod(text.c_str(), &end);
    if (end == nullptr || *end != '\0') {
        fail("failed to parse " + label + " from '" + text + "'");
    }
    return value;
}

std::vector<std::string_view> split_tabs(const std::string& line) {
    std::vector<std::string_view> fields;
    std::size_t start = 0;
    while (start <= line.size()) {
        const std::size_t tab = line.find('\t', start);
        if (tab == std::string::npos) {
            fields.emplace_back(line.data() + start, line.size() - start);
            break;
        }
        fields.emplace_back(line.data() + start, tab - start);
        start = tab + 1;
    }
    return fields;
}

template <typename Fn>
void for_each_cigar_op(std::string_view cigar, Fn&& fn) {
    std::size_t i = 0;
    while (i < cigar.size()) {
        std::size_t j = i;
        while (j < cigar.size() && std::isdigit(static_cast<unsigned char>(cigar[j]))) {
            ++j;
        }
        if (j == i || j >= cigar.size()) {
            fail("malformed CIGAR '" + std::string(cigar) + "'");
        }
        const i64 len = parse_integer<i64>(cigar.substr(i, j - i), "CIGAR length");
        fn(len, cigar[j]);
        i = j + 1;
    }
}

struct InputFile {
    std::ifstream file;
    std::istream* stream = nullptr;

    explicit InputFile(const std::string& path) {
        if (path == "-") {
            stream = &std::cin;
        } else {
            file.open(path);
            if (!file) {
                fail("failed to open '" + path + "'");
            }
            stream = &file;
        }
    }

    std::istream& get() { return *stream; }
};

struct IndexedInterval {
    i64 start = 0;
    i64 end = 0;
    std::size_t first_possible = 0;
};

void sort_intervals(std::vector<IndexedInterval>& intervals) {
    std::sort(intervals.begin(), intervals.end(), [](const IndexedInterval& lhs, const IndexedInterval& rhs) {
        if (lhs.start != rhs.start) {
            return lhs.start < rhs.start;
        }
        return lhs.end < rhs.end;
    });
}

void merge_intervals(std::vector<IndexedInterval>& intervals) {
    if (intervals.empty()) {
        return;
    }
    sort_intervals(intervals);
    std::size_t keep = 0;
    for (std::size_t i = 1; i < intervals.size(); ++i) {
        if (intervals[keep].end >= intervals[i].start) {
            intervals[keep].end = std::max(intervals[keep].end, intervals[i].end);
        } else {
            ++keep;
            intervals[keep] = intervals[i];
        }
    }
    intervals.resize(keep + 1);
}

void index_intervals(std::vector<IndexedInterval>& intervals) {
    if (intervals.empty()) {
        return;
    }
    sort_intervals(intervals);
    intervals[0].first_possible = 0;
    std::size_t k = 0;
    i64 k_end = intervals[0].end;
    for (std::size_t i = 1; i < intervals.size(); ++i) {
        if (k_end <= intervals[i].start) {
            for (++k; k < i; ++k) {
                if (intervals[k].end > intervals[i].start) {
                    break;
                }
            }
            k_end = intervals[k].end;
        }
        intervals[i].first_possible = k;
    }
}

long find_interval_index(const std::vector<IndexedInterval>& intervals, i64 x) {
    long left = -1;
    long right = static_cast<long>(intervals.size());
    while (right - left > 1) {
        const long mid = left + ((right - left) >> 1);
        if (intervals[mid].start > x) {
            right = mid;
        } else if (intervals[mid].start < x) {
            left = mid;
        } else {
            return mid;
        }
    }
    return left;
}

std::vector<std::size_t> find_overlaps(const std::vector<IndexedInterval>& intervals, i64 start, i64 end) {
    std::vector<std::size_t> hits;
    if (intervals.empty() || start >= end) {
        return hits;
    }
    const long idx = find_interval_index(intervals, start);
    std::size_t begin = idx < 0 ? 0 : intervals[static_cast<std::size_t>(idx)].first_possible;
    for (std::size_t i = begin; i < intervals.size(); ++i) {
        if (intervals[i].start >= end) {
            break;
        }
        if (start < intervals[i].end) {
            hits.push_back(i);
        }
    }
    return hits;
}

std::unordered_map<std::string, std::vector<IndexedInterval>> read_bed_regions(const std::string& path, bool merge) {
    InputFile input(path);
    std::unordered_map<std::string, std::vector<IndexedInterval>> bed;
    std::string line;
    while (std::getline(input.get(), line)) {
        if (line.empty()) {
            continue;
        }
        const auto fields = split_tabs(line);
        if (fields.size() < 3) {
            fail("BED line has fewer than 3 columns: '" + line + "'");
        }
        auto& intervals = bed[std::string(fields[0])];
        intervals.push_back({parse_integer<i64>(fields[1], "BED start"), parse_integer<i64>(fields[2], "BED end"), 0});
    }
    for (auto& [_, intervals] : bed) {
        if (merge) {
            merge_intervals(intervals);
        } else {
            sort_intervals(intervals);
        }
        index_intervals(intervals);
    }
    return bed;
}

std::optional<std::string_view> find_tag_value(const std::vector<std::string_view>& fields, std::size_t start, std::string_view prefix) {
    for (std::size_t i = start; i < fields.size(); ++i) {
        if (starts_with(fields[i], prefix)) {
            return fields[i].substr(prefix.size());
        }
    }
    return std::nullopt;
}

void usage_main(std::ostream& out) {
    out << "Usage: refract <command> [arguments]\n";
    out << "Lift BED intervals through a PAF alignment, as in paftools.js liftover.\n";
    out << "Supported commands:\n";
    out << "  build-liftover-index  precompile a PAF into a reusable liftover index\n";
    out << "  liftover   lift BED intervals through a PAF alignment using cg:Z\n";
    out << "  version    print the refract version\n";
}

void usage_liftover(std::ostream& out, i64 min_mapq, i64 min_len, double max_div) {
    out << "Usage: refract liftover [options] <aln.paf> <query.bed>\n";
    out << "   or: refract liftover [options] --index <index.rfx> <query.bed>\n";
    out << "Options:\n";
    out << "  -i, --index FILE  use a prebuilt liftover index instead of a raw PAF\n";
    out << "  -m         merge BED intervals before lift-over\n";
    out << "  -q INT     minimum mapping quality [" << min_mapq << "]\n";
    out << "  -l INT     minimum alignment length [" << min_len << "]\n";
    out << "  -d FLOAT   maximum divergence (<1 enables filtering) [" << max_div << "]\n";
}

void usage_build_liftover_index(std::ostream& out) {
    out << "Usage: refract build-liftover-index <aln.paf> <out.rfx>\n";
}

struct LiftoverEvent {
    i64 query_pos = 0;
    int edge = 0;
    std::size_t region_index = 0;
    i64 target_pos = -2;
};

struct LiftoverSegment {
    i64 query_start = 0;
    i64 query_end = 0;
    i64 target_start = 0;
    char op = 'M';
};

struct LiftoverRecord {
    std::string target_name;
    i64 order = 0;
    i64 qlen = 0;
    i64 qstart = 0;
    i64 qend = 0;
    char strand = '+';
    i64 tstart = 0;
    i64 tend = 0;
    i64 mlen = 0;
    i64 blen = 0;
    i64 mapq = 0;
    i64 n_gap_bases = 0;
    i64 n_gap_opens = 0;
    char tp = 'P';
    std::vector<LiftoverSegment> segments;
};

struct LiftoverGroup {
    std::vector<LiftoverRecord> records;
    std::vector<IndexedInterval> spans;
};

using LiftoverDb = std::unordered_map<std::string, LiftoverGroup>;

struct LiftoverOptions {
    bool merge = false;
    i64 min_mapq = 5;
    i64 min_len = 50000;
    double max_div = 2.0;
    std::optional<std::string> index_path;
    std::string paf_path;
    std::string bed_path;
};

struct BinaryWriter {
    std::ofstream out;

    explicit BinaryWriter(const std::string& path) : out(path, std::ios::binary) {
        if (!out) {
            fail("failed to open '" + path + "' for writing");
        }
    }

    template <typename T>
    void write_pod(const T& value) {
        out.write(reinterpret_cast<const char*>(&value), sizeof(T));
        if (!out) {
            fail("failed writing binary index");
        }
    }

    void write_string(const std::string& value) {
        const std::uint32_t len = static_cast<std::uint32_t>(value.size());
        write_pod(len);
        out.write(value.data(), static_cast<std::streamsize>(value.size()));
        if (!out) {
            fail("failed writing binary index string");
        }
    }
};

struct BinaryReader {
    std::ifstream in;

    explicit BinaryReader(const std::string& path) : in(path, std::ios::binary) {
        if (!in) {
            fail("failed to open '" + path + "' for reading");
        }
    }

    template <typename T>
    T read_pod() {
        T value{};
        in.read(reinterpret_cast<char*>(&value), sizeof(T));
        if (!in) {
            fail("failed reading binary index");
        }
        return value;
    }

    std::string read_string() {
        const auto len = read_pod<std::uint32_t>();
        std::string value(len, '\0');
        in.read(value.data(), static_cast<std::streamsize>(len));
        if (!in) {
            fail("failed reading binary index string");
        }
        return value;
    }
};

constexpr char kLiftoverIndexMagic[] = "RFXLIF1";

void finalize_liftover_group(LiftoverGroup& group) {
    std::sort(group.records.begin(), group.records.end(), [](const LiftoverRecord& lhs, const LiftoverRecord& rhs) {
        if (lhs.qstart != rhs.qstart) {
            return lhs.qstart < rhs.qstart;
        }
        return lhs.qend < rhs.qend;
    });
    group.spans.clear();
    group.spans.reserve(group.records.size());
    for (const auto& record : group.records) {
        group.spans.push_back({record.qstart, record.qend, 0});
    }
    index_intervals(group.spans);
}

void finalize_liftover_db(LiftoverDb& db) {
    for (auto& [_, group] : db) {
        finalize_liftover_group(group);
    }
}

LiftoverRecord parse_liftover_record_from_fields(const std::vector<std::string_view>& fields, std::size_t line_no) {
    if (fields.size() < 12) {
        fail("PAF line has fewer than 12 fields on line " + std::to_string(line_no));
    }
    const auto tp = find_tag_value(fields, 12, "tp:A:");
    const auto cg = find_tag_value(fields, 12, "cg:Z:");

    LiftoverRecord record;
    record.order = static_cast<i64>(line_no);
    record.qlen = parse_integer<i64>(fields[1], "query length");
    record.qstart = parse_integer<i64>(fields[2], "query start");
    record.qend = parse_integer<i64>(fields[3], "query end");
    record.strand = fields[4].empty() ? '+' : fields[4][0];
    record.target_name = std::string(fields[5]);
    record.tstart = parse_integer<i64>(fields[7], "target start");
    record.tend = parse_integer<i64>(fields[8], "target end");
    record.mlen = parse_integer<i64>(fields[9], "matching length");
    record.blen = parse_integer<i64>(fields[10], "block length");
    record.mapq = parse_integer<i64>(fields[11], "mapping quality");
    record.tp = tp.has_value() && !tp->empty() ? (*tp)[0] : '\0';

    if ((record.tp == 'P' || record.tp == 'I') && !cg.has_value()) {
        fail("liftover requires cg:Z on PAF line " + std::to_string(line_no));
    }

    if (!cg.has_value()) {
        return record;
    }

    i64 x = record.tstart;
    i64 y = record.strand == '+' ? record.qstart : record.qlen - record.qend;
    for_each_cigar_op(*cg, [&](i64 len, char op) {
        if (op == 'D') {
            x += len;
            record.n_gap_bases += len;
            ++record.n_gap_opens;
            return;
        }
        if (op == 'I') {
            record.segments.push_back({y, y + len, x, 'I'});
            y += len;
            record.n_gap_bases += len;
            ++record.n_gap_opens;
            return;
        }
        if (op == 'M' || op == '=' || op == 'X') {
            record.segments.push_back({y, y + len, x, 'M'});
            y += len;
            x += len;
            return;
        }
        fail("unsupported liftover CIGAR op '" + std::string(1, op) + "' on line " + std::to_string(line_no));
    });

    const i64 expected_y = record.strand == '+' ? record.qend : record.qlen - record.qstart;
    if (x != record.tend || y != expected_y) {
        fail("cg:Z is inconsistent with mapping coordinates on line " + std::to_string(line_no));
    }

    return record;
}

bool liftover_record_passes_filters(const LiftoverRecord& record, const LiftoverOptions& opt) {
    if (record.tp != 'P' && record.tp != 'I') {
        return false;
    }
    if (record.mapq < opt.min_mapq || record.blen < opt.min_len) {
        return false;
    }
    // paftools only applies the divergence filter when -d < 1; the 2.0 default is off.
    if (opt.max_div >= 0.0 && opt.max_div < 1.0) {
        const i64 mismatches = record.blen - record.mlen - record.n_gap_bases;
        const i64 diff2 = mismatches + record.n_gap_opens;
        const double div = static_cast<double>(diff2) / static_cast<double>(diff2 + record.mlen);
        if (div > opt.max_div) {
            return false;
        }
    }
    return true;
}

std::optional<i64> lift_query_position(const LiftoverRecord& record, i64 query_pos) {
    long left = -1;
    long right = static_cast<long>(record.segments.size());
    while (right - left > 1) {
        const long mid = left + ((right - left) >> 1);
        if (record.segments[static_cast<std::size_t>(mid)].query_start > query_pos) {
            right = mid;
        } else {
            left = mid;
        }
    }
    if (left < 0) {
        return std::nullopt;
    }
    const auto& segment = record.segments[static_cast<std::size_t>(left)];
    if (query_pos < segment.query_start || query_pos >= segment.query_end) {
        return std::nullopt;
    }
    if (segment.op == 'M') {
        return segment.target_start + (query_pos - segment.query_start);
    }
    // Inside an insertion: every query base collapses to the block's target start.
    return segment.target_start;
}

template <typename EmitFn>
void emit_liftover_hits_for_record(const std::string& qname,
                                   const std::vector<IndexedInterval>& regs,
                                   const std::vector<std::size_t>& overlaps,
                                   const LiftoverRecord& record,
                                   EmitFn&& emit) {
    std::vector<LiftoverEvent> events;
    std::vector<std::pair<i64, i64>> results;
    events.reserve(overlaps.size() * 2);
    results.assign(overlaps.size(), {-2, -2});

    for (std::size_t i = 0; i < overlaps.size(); ++i) {
        const auto& reg = regs[overlaps[i]];
        if (record.strand == '+') {
            events.push_back({reg.start, 0, i, -2});
            events.push_back({reg.end - 1, 1, i, -2});
        } else {
            // Segments for - strand are in reverse-complement coordinates (see the
            // qlen - qend start above), so mirror the BED interval. The -1 turns the
            // half-open end into the inclusive last base.
            events.push_back({record.qlen - reg.end, 0, i, -2});
            events.push_back({record.qlen - reg.start - 1, 1, i, -2});
        }
    }

    for (auto& event : events) {
        if (const auto lifted = lift_query_position(record, event.query_pos); lifted.has_value()) {
            event.target_pos = *lifted;
        }
    }

    for (const auto& event : events) {
        if (event.edge == 0) {
            results[event.region_index].first = event.target_pos;
        } else {
            results[event.region_index].second = event.target_pos + 1;
        }
    }

    for (std::size_t i = 0; i < overlaps.size(); ++i) {
        const auto& reg = regs[overlaps[i]];
        std::string name = qname + "_" + std::to_string(reg.start) + "_" + std::to_string(reg.end);
        if (results[i].first < 0) {
            name += "_t5";
            results[i].first = record.tstart;
        }
        if (results[i].second < 0) {
            name += "_t3";
            results[i].second = record.tend;
        }
        emit(record.target_name + '\t' + std::to_string(results[i].first) + '\t' + std::to_string(results[i].second) +
             '\t' + name + "\t0\t" + std::string(1, record.strand));
    }
}

void write_liftover_index(const LiftoverDb& db, const std::string& path) {
    BinaryWriter writer(path);
    writer.out.write(kLiftoverIndexMagic, sizeof(kLiftoverIndexMagic) - 1);
    const std::uint32_t version = 1;
    writer.write_pod(version);

    std::vector<std::string> qnames;
    qnames.reserve(db.size());
    for (const auto& [qname, _] : db) {
        qnames.push_back(qname);
    }
    std::sort(qnames.begin(), qnames.end());

    writer.write_pod<std::uint64_t>(static_cast<std::uint64_t>(qnames.size()));
    for (const auto& qname : qnames) {
        const auto& group = db.at(qname);
        writer.write_string(qname);
        writer.write_pod<std::uint64_t>(static_cast<std::uint64_t>(group.records.size()));
        for (const auto& record : group.records) {
            writer.write_string(record.target_name);
            writer.write_pod(record.order);
            writer.write_pod(record.qlen);
            writer.write_pod(record.qstart);
            writer.write_pod(record.qend);
            writer.write_pod(record.tstart);
            writer.write_pod(record.tend);
            writer.write_pod(record.mlen);
            writer.write_pod(record.blen);
            writer.write_pod(record.mapq);
            writer.write_pod(record.n_gap_bases);
            writer.write_pod(record.n_gap_opens);
            writer.write_pod(record.strand);
            writer.write_pod(record.tp);
            writer.write_pod<std::uint64_t>(static_cast<std::uint64_t>(record.segments.size()));
            for (const auto& segment : record.segments) {
                writer.write_pod(segment.query_start);
                writer.write_pod(segment.query_end);
                writer.write_pod(segment.target_start);
                writer.write_pod(segment.op);
            }
        }
    }
}

LiftoverDb read_liftover_index(const std::string& path) {
    BinaryReader reader(path);
    char magic[sizeof(kLiftoverIndexMagic) - 1];
    reader.in.read(magic, sizeof(magic));
    if (!reader.in || std::string(magic, sizeof(magic)) != std::string(kLiftoverIndexMagic, sizeof(kLiftoverIndexMagic) - 1)) {
        fail("invalid liftover index magic in '" + path + "'");
    }
    const auto version = reader.read_pod<std::uint32_t>();
    if (version != 1) {
        fail("unsupported liftover index version in '" + path + "'");
    }

    LiftoverDb db;
    const auto group_count = reader.read_pod<std::uint64_t>();
    for (std::uint64_t g = 0; g < group_count; ++g) {
        auto qname = reader.read_string();
        auto& group = db[qname];
        const auto n_records = reader.read_pod<std::uint64_t>();
        group.records.reserve(static_cast<std::size_t>(n_records));
        for (std::uint64_t r = 0; r < n_records; ++r) {
            LiftoverRecord record;
            record.target_name = reader.read_string();
            record.order = reader.read_pod<i64>();
            record.qlen = reader.read_pod<i64>();
            record.qstart = reader.read_pod<i64>();
            record.qend = reader.read_pod<i64>();
            record.tstart = reader.read_pod<i64>();
            record.tend = reader.read_pod<i64>();
            record.mlen = reader.read_pod<i64>();
            record.blen = reader.read_pod<i64>();
            record.mapq = reader.read_pod<i64>();
            record.n_gap_bases = reader.read_pod<i64>();
            record.n_gap_opens = reader.read_pod<i64>();
            record.strand = reader.read_pod<char>();
            record.tp = reader.read_pod<char>();
            const auto n_segments = reader.read_pod<std::uint64_t>();
            record.segments.reserve(static_cast<std::size_t>(n_segments));
            for (std::uint64_t s = 0; s < n_segments; ++s) {
                LiftoverSegment seg;
                seg.query_start = reader.read_pod<i64>();
                seg.query_end = reader.read_pod<i64>();
                seg.target_start = reader.read_pod<i64>();
                seg.op = reader.read_pod<char>();
                record.segments.push_back(std::move(seg));
            }
            group.records.push_back(std::move(record));
        }
        finalize_liftover_group(group);
    }
    return db;
}

int run_build_liftover_index(const std::vector<std::string>& args) {
    if (args.size() != 2) {
        usage_build_liftover_index(std::cerr);
        return 1;
    }

    InputFile input(args[0]);
    LiftoverDb db;
    std::string line;
    std::size_t line_no = 0;
    while (std::getline(input.get(), line)) {
        ++line_no;
        if (line.empty()) {
            continue;
        }
        const auto fields = split_tabs(line);
        if (fields.size() < 12) {
            continue;
        }
        const auto tp = find_tag_value(fields, 12, "tp:A:");
        if (!tp.has_value() || (*tp != "P" && *tp != "I")) {
            continue;
        }
        const std::string qname(fields[0]);
        db[qname].records.push_back(parse_liftover_record_from_fields(fields, line_no));
    }
    finalize_liftover_db(db);
    write_liftover_index(db, args[1]);
    return 0;
}

int run_liftover(const std::vector<std::string>& args) {
    LiftoverOptions opt;
    std::vector<std::string> positional;
    for (std::size_t i = 0; i < args.size(); ++i) {
        if (args[i] == "-m") {
            opt.merge = true;
        } else if (args[i] == "-i" || args[i] == "--index") {
            if (i + 1 >= args.size()) {
                usage_liftover(std::cerr, opt.min_mapq, opt.min_len, opt.max_div);
                return 1;
            }
            opt.index_path = args[++i];
        } else if (args[i] == "-q") {
            if (i + 1 >= args.size()) {
                usage_liftover(std::cerr, opt.min_mapq, opt.min_len, opt.max_div);
                return 1;
            }
            opt.min_mapq = parse_integer<i64>(args[++i], "mapping quality");
        } else if (args[i] == "-l") {
            if (i + 1 >= args.size()) {
                usage_liftover(std::cerr, opt.min_mapq, opt.min_len, opt.max_div);
                return 1;
            }
            opt.min_len = parse_integer<i64>(args[++i], "alignment length");
        } else if (args[i] == "-d") {
            if (i + 1 >= args.size()) {
                usage_liftover(std::cerr, opt.min_mapq, opt.min_len, opt.max_div);
                return 1;
            }
            opt.max_div = parse_double(args[++i], "divergence");
        } else if (args[i] == "-h" || args[i] == "--help") {
            usage_liftover(std::cout, opt.min_mapq, opt.min_len, opt.max_div);
            return 0;
        } else if (!args[i].empty() && args[i][0] == '-') {
            fail("unknown liftover option '" + args[i] + "'");
        } else {
            positional.push_back(args[i]);
        }
    }
    if (opt.index_path.has_value()) {
        if (positional.size() != 1) {
            usage_liftover(std::cerr, opt.min_mapq, opt.min_len, opt.max_div);
            return 1;
        }
        opt.bed_path = positional[0];
    } else {
        if (positional.size() != 2) {
            usage_liftover(std::cerr, opt.min_mapq, opt.min_len, opt.max_div);
            return 1;
        }
        opt.paf_path = positional[0];
        opt.bed_path = positional[1];
    }

    auto bed = read_bed_regions(opt.bed_path, opt.merge);
    if (opt.index_path.has_value()) {
        const auto db = read_liftover_index(*opt.index_path);
        std::vector<std::pair<i64, std::string>> buffered;
        for (const auto& [qname, regs] : bed) {
            const auto db_it = db.find(qname);
            if (db_it == db.end()) {
                continue;
            }
            for (const auto& record : db_it->second.records) {
                if (!liftover_record_passes_filters(record, opt)) {
                    continue;
                }
                const auto overlaps = find_overlaps(regs, record.qstart, record.qend);
                if (overlaps.empty()) {
                    continue;
                }
                emit_liftover_hits_for_record(qname, regs, overlaps, record, [&](const std::string& row) {
                    buffered.push_back({record.order, row});
                });
            }
        }
        // Indexed mode walks the BED map, not the PAF, so restore PAF order here.
        std::stable_sort(buffered.begin(), buffered.end(), [](const auto& lhs, const auto& rhs) {
            return lhs.first < rhs.first;
        });
        for (const auto& [_, row] : buffered) {
            std::cout << row << '\n';
        }
    } else {
        InputFile input(opt.paf_path);
        std::string line;
        std::size_t line_no = 0;
        while (std::getline(input.get(), line)) {
            ++line_no;
            if (line.empty()) {
                continue;
            }
            const auto fields = split_tabs(line);
            if (fields.size() < 12) {
                continue;
            }
            const std::string qname(fields[0]);
            const auto bed_it = bed.find(qname);
            if (bed_it == bed.end()) {
                continue;
            }
            const auto record = parse_liftover_record_from_fields(fields, line_no);
            if (!liftover_record_passes_filters(record, opt)) {
                continue;
            }
            const auto overlaps = find_overlaps(bed_it->second, record.qstart, record.qend);
            if (overlaps.empty()) {
                continue;
            }
            emit_liftover_hits_for_record(qname, bed_it->second, overlaps, record, [&](const std::string& row) {
                std::cout << row << '\n';
            });
        }
    }

    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    std::vector<std::string> args;
    args.reserve(static_cast<std::size_t>(argc > 0 ? argc - 1 : 0));
    for (int i = 1; i < argc; ++i) {
        args.emplace_back(argv[i]);
    }

    if (args.empty()) {
        usage_main(std::cerr);
        return 1;
    }

    const std::string cmd = args.front();
    const std::vector<std::string> sub_args(args.begin() + 1, args.end());

    try {
        if (cmd == "build-liftover-index") {
            return run_build_liftover_index(sub_args);
        }
        if (cmd == "liftover" || cmd == "liftOver") {
            return run_liftover(sub_args);
        }
        if (cmd == "version" || cmd == "--version") {
            std::cout << kVersion << '\n';
            return 0;
        }
        if (cmd == "help" || cmd == "--help" || cmd == "-h") {
            usage_main(std::cout);
            return 0;
        }
        fail("unrecognized command '" + cmd + "'");
    } catch (const std::exception& ex) {
        std::cerr << "error: " << ex.what() << '\n';
        return 1;
    }
}
