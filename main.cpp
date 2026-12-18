#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

using Int = std::int64_t;
using Seed = std::uint64_t;
constexpr int period = 104;
constexpr Int missing = -1;

struct Point {
    Int x = 0, y = 0;
    bool operator==(Point p) const { return x == p.x && y == p.y; }
};

Seed mix(Seed x) {
    x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

struct PointHash {
    std::size_t operator()(Point p) const {
        return mix(mix(static_cast<Seed>(p.x)) ^
                   mix(static_cast<Seed>(p.y) + UINT64_C(0x9e3779b97f4a7c15)));
    }
};

using Black = std::unordered_set<Point, PointHash>;
struct State { Point position; int heading = 0; };
struct Step { State before; bool black; };

Step advance(State& ant, Black& black) {
    const Point p = ant.position;
    const bool was_black = !black.insert(p).second;
    if (was_black) black.erase(p);
    const Step step{ant, was_black};
    static constexpr Point cardinal[] = {{0,1}, {1,0}, {0,-1}, {-1,0}};
    ant.heading = (ant.heading + (was_black ? 3 : 1)) % 4;
    ant.position.x += cardinal[ant.heading].x;
    ant.position.y += cardinal[ant.heading].y;
    return step;
}

struct Options {
    int R = 10, radii = 20;
    double p = 0.25;
    Int runs = 100, steps = 10000, periods = 3, trajectory = 0;
    Seed seed = 42;
    bool stop = true, single_seed = false;
    std::filesystem::path output = ".";
};

template<class T>
T integer(const std::string& input) {
    T result{};
    const auto end = input.data() + input.size();
    const auto parsed = std::from_chars(input.data(), end, result);
    if (parsed.ec != std::errc{} || parsed.ptr != end)
        throw std::invalid_argument("Inteiro invalido: " + input);
    return result;
}

Options parse(const std::vector<std::string>& arguments) {
    Options o;
    for (std::size_t i = 0; i < arguments.size(); ++i) {
        const auto& key = arguments[i];
        if (key == "--continue") { o.stop = false; continue; }
        if (key == "--single-seed") { o.single_seed = true; continue; }
        if (++i == arguments.size()) throw std::invalid_argument("Falta valor para " + key);
        const auto& v = arguments[i];
        if (key == "--R") o.R = integer<int>(v);
        else if (key == "--p") {
            std::size_t used = 0;
            o.p = std::stod(v, &used);
            if (used != v.size()) throw std::invalid_argument("p invalido");
        } else if (key == "--M") o.runs = integer<Int>(v);
        else if (key == "--seed") o.seed = integer<Seed>(v);
        else if (key == "--n-max") o.radii = integer<int>(v);
        else if (key == "--max-steps") o.steps = integer<Int>(v);
        else if (key == "--highway-periods") o.periods = integer<Int>(v);
        else if (key == "--trajectory") o.trajectory = integer<Int>(v);
        else if (key == "--out") o.output = v;
        else throw std::invalid_argument("Opcao desconhecida: " + key);
    }
    if (o.R < 0 || o.R > 2000 || !(o.p >= 0 && o.p <= 1) ||
        o.runs < 1 || o.runs >= std::numeric_limits<Int>::max() ||
        o.radii < 1 || o.radii > 2000 || o.steps < 0 || o.steps > 10000000 ||
        o.periods < 2 || o.periods > std::numeric_limits<Int>::max() / period ||
        o.trajectory < 0 || o.trajectory > o.runs || (o.single_seed && o.runs != 1))
        throw std::invalid_argument("Parametros fora dos limites; consulte --help.");
    return o;
}

Black initialize(const Options& o, Seed seed) {
    Black black;
    if (o.p == 0) return black;
    std::mt19937_64 rng(seed);
    const auto threshold = static_cast<Seed>(std::ceil(std::ldexp(o.p, 53)));
    for (Int x = -o.R; x <= o.R; ++x)
        for (Int y = -o.R; y <= o.R; ++y)
            if ((rng() >> 11) < threshold) black.insert({x,y});
    return black;
}

struct Geometry {
    int radius, side;
    std::vector<int> layers;
    std::vector<Int> count, size;

    explicit Geometry(int n) : radius(n), side(2*n-1),
        layers(static_cast<std::size_t>(side)*side), count(n+1), size(n+1) {
        std::vector<Int> squares(n+1);
        for (Int r = 0; r <= n; ++r) squares[r] = r*r;
        for (Int x = 1-n; x < n; ++x)
            for (Int y = 1-n; y < n; ++y) {
                const Int distance = x*x + y*y;
                if (distance >= squares.back()) continue;
                const auto layer = static_cast<int>(
                    std::upper_bound(squares.begin(), squares.end(), distance) - squares.begin());
                layers[index({x,y})] = layer;
                ++count[layer];
            }
        for (int r = 1; r <= n; ++r) size[r] = size[r-1] + count[r];
    }

    bool in_square(Point p) const {
        return p.x > -radius && p.x < radius && p.y > -radius && p.y < radius;
    }

    std::size_t index(Point p) const {
        return static_cast<std::size_t>((p.x + radius - 1)*side + p.y + radius - 1);
    }
};

struct Coverage {
    const Geometry& geometry;
    std::vector<Int> first, remaining, time;
    int completed = 0;

    explicit Coverage(const Geometry& g) : geometry(g), first(g.layers.size(), missing),
        remaining(g.count), time(g.count.size(), missing) { visit({0,0}, 0); }

    void visit(Point p, Int t) {
        if (!geometry.in_square(p)) return;
        const auto i = geometry.index(p);
        const int layer = geometry.layers[i];
        if (layer == 0 || first[i] != missing) return;
        first[i] = t;
        --remaining[layer];
        while (completed < geometry.radius && remaining[completed+1] == 0)
            time[++completed] = t;
    }

    std::vector<Int> visited_through(Int horizon) const {
        std::vector<Int> visited(time.size());
        for (std::size_t i = 0; i < first.size(); ++i)
            if (first[i] != missing && first[i] <= horizon) ++visited[geometry.layers[i]];
        for (std::size_t r = 1; r < visited.size(); ++r) visited[r] += visited[r-1];
        return visited;
    }
};

bool diagonal_period(State from, State to) {
    return from.heading == to.heading &&
           std::abs(to.position.x - from.position.x) == 2 &&
           std::abs(to.position.y - from.position.y) == 2;
}

std::string color_word(const std::vector<Step>& history, std::size_t start) {
    std::string word;
    for (int i = 0; i < period; ++i) word += history[start+i].black ? '1' : '0';
    return word;
}

std::string reference_word() {
    constexpr Int calibration_steps = 12000;
    constexpr Int blocks = 8;
    Black black;
    State ant;
    std::vector<Step> history;
    for (Int t = 0; t < calibration_steps; ++t) history.push_back(advance(ant, black));
    const auto start = history.size() - blocks*period;
    const auto word = color_word(history, start);
    for (std::size_t i = start; i < history.size(); i += period) {
        const auto end = i + period;
        const State next = end == history.size() ? ant : history[end].before;
        if (color_word(history, i) != word || !diagonal_period(history[i].before, next))
            throw std::logic_error("Calibracao da assinatura falhou");
    }
    const std::string doubled = word + word;
    if (doubled.find(word, 1) != period)
        throw std::logic_error("A assinatura nao tem periodo minimo 104");
    return doubled;
}

struct Detector {
    const std::string& reference;
    Int periods;
    Int matches = 0, start = missing, detection = missing;

    void observe(const std::vector<Step>& history, State current) {
        const auto t = static_cast<Int>(history.size());
        if (detection != missing || t <= period) return;
        if (history[t-1].black != history[t-1-period].black) {
            matches = 0;
            return;
        }
        ++matches;
        if (matches != (periods-1)*period) return;
        const Int begin = t - period - matches;
        if (reference.find(color_word(history, begin)) == std::string::npos) return;
        if (!diagonal_period(history[begin].before, history[begin+period].before)) return;
        if (!diagonal_period(history[t-period].before, current)) return;
        start = begin;
        detection = t;
    }
};

std::ofstream csv(const std::filesystem::path& path) {
    std::ofstream stream;
    stream.exceptions(std::ios::failbit | std::ios::badbit);
    try { stream.open(path); }
    catch (const std::ios_base::failure&) {
        throw std::runtime_error("Falha ao abrir " + path.string());
    }
    stream.imbue(std::locale::classic());
    stream << std::setprecision(std::numeric_limits<double>::max_digits10);
    return stream;
}

std::string field(Int value) {
    return value == missing ? "" : std::to_string(value);
}

void export_trajectory(const std::filesystem::path& path, Int id,
                       const std::vector<Step>& history, State final_state) {
    auto out = csv(path);
    out << "simulation_id,t,x,y,heading,black_before,turn\n";
    const auto position = [&](std::size_t t, State s) {
        out << id << ',' << t << ',' << s.position.x << ',' << s.position.y
            << ',' << s.heading << ',';
    };
    for (std::size_t t = 0; t < history.size(); ++t) {
        const auto step = history[t];
        position(t, step.before);
        out << step.black << ',' << (step.black ? "L" : "R") << '\n';
    }
    position(history.size(), final_state);
    out << ",\n";
    out.close();
}

void run(const Options& o) {
    const Geometry geometry(o.radii);
    const auto reference = reference_word();
    const auto impossible = std::upper_bound(geometry.size.begin(), geometry.size.end(), o.steps+1);
    if (impossible != geometry.size.end())
        std::cerr << "Cobertura impossivel pelo orcamento para raios "
                  << impossible - geometry.size.begin() << " a " << o.radii
                  << "; monitoramento parcial mantido.\n";
    if (o.steps < o.periods*period)
        std::cerr << "Orcamento inferior a 104 * highway_periods; deteccao indisponivel.\n";
    std::filesystem::create_directories(o.output);
    auto runs = csv(o.output / "realizacoes.csv");
    auto covers = csv(o.output / "tempos_cobertura.csv");
    runs << "simulation_id,seed,master_seed,initial_region_radius,initial_black_probability,"
            "initial_black_count,n_max,max_steps,highway_periods,stop_on_detection,steps_executed,"
            "highway_detected,highway_start,highway_detection_time,transient_end,termination_reason,"
            "max_covered_radius_transient,max_covered_radius_executed\n";
    covers << "simulation_id,radius,disk_size,cover_time,coverage_observed,normalized_log_cover_time,"
              "censoring_time,visited_cells_transient,coverage_fraction_transient,cover_time_executed,"
              "coverage_observed_executed,coverage_possible_within_budget,termination_reason\n";

    std::mt19937_64 master(o.seed);
    for (Int id = 1; id <= o.runs; ++id) {
        const Seed seed = o.single_seed ? o.seed : master();
        auto black = initialize(o, seed);
        const auto initial_count = black.size();
        State ant;
        Coverage coverage(geometry);
        Detector detector{reference, o.periods};
        std::vector<Step> history;
        Int t = 0;
        for (; t < o.steps;) {
            history.push_back(advance(ant, black));
            coverage.visit(ant.position, ++t);
            detector.observe(history, ant);
            if (o.stop && detector.detection != missing) break;
        }

        const bool detected = detector.detection != missing;
        const Int horizon = detected ? detector.start : t;
        const char* reason = detected && o.stop ? "highway_detected" : "step_limit";
        const auto visited = coverage.visited_through(horizon);
        int transient_radius = 0;
        for (int r = 1; r <= o.radii; ++r) {
            const Int full = coverage.time[r];
            const bool observed = full != missing && full <= horizon;
            if (observed) transient_radius = r;
            covers << id << ',' << r << ',' << geometry.size[r] << ','
                   << field(observed ? full : missing) << ',' << observed << ',';
            if (observed && r >= 2) {
                const double log_radius = std::log(r);
                covers << std::log(full) / (log_radius * log_radius);
            }
            covers << ',' << field(observed ? missing : horizon)
                   << ',' << visited[r] << ',' << static_cast<double>(visited[r])/geometry.size[r]
                   << ',' << field(full) << ',' << (full != missing) << ','
                   << (geometry.size[r] <= o.steps + 1) << ',' << reason << '\n';
        }
        runs << id << ',' << seed << ',' << o.seed << ',' << o.R << ',' << o.p << ','
             << initial_count << ',' << o.radii << ',' << o.steps << ',' << o.periods << ','
             << o.stop << ',' << t << ',' << detected << ',' << field(detector.start) << ','
             << field(detector.detection) << ',' << horizon << ',' << reason << ','
             << transient_radius << ',' << coverage.completed << '\n';
        if (o.trajectory == id)
            export_trajectory(o.output / "trajetoria.csv", id, history, ant);
    }
    runs.close();
    covers.close();
}

int main() {
    try {
        std::string line;
        std::getline(std::cin, line);
        if (std::cin.bad()) throw std::runtime_error("Falha ao ler os parametros");

        std::istringstream input(line);
        std::vector<std::string> arguments;
        while (input >> std::ws && !input.eof()) {
            std::string argument;
            if (!(input >> std::quoted(argument)))
                throw std::invalid_argument("Parametro entre aspas invalidas");
            arguments.push_back(argument);
        }

        if (arguments.size() == 1 && arguments.front() == "--help") {
            std::cout << "Informe uma linha pela entrada padrao. Linha vazia usa os padroes.\n"
                         "Opcoes: [--R 10] [--p 0.25] [--M 100] [--seed 42]\n"
                         "  [--n-max 20] [--max-steps 10000] [--highway-periods 3]\n"
                         "  [--out .] [--trajectory ID] [--continue] [--single-seed]\n"
                         "R: 0..2000; p: 0..1; M: inteiro positivo; seed: uint64.\n"
                         "n-max: 1..2000; max-steps: 0..10000000; highway-periods: >=2.\n"
                         "trajectory: 0 desativa; 1..M seleciona. --single-seed exige M=1.\n";
            return 0;
        }
        run(parse(arguments));
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Erro: " << e.what() << '\n';
        return 1;
    }
}
