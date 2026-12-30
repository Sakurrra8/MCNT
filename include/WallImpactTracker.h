#pragma once
#include <atomic>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

double cosIncidence(double x1, double y1, double x2, double y2, double vx, double vy);
double cosIncidence3D(double x1, double y1, double x2, double y2, double vx, double vy, double vz);

enum class WallH5OutputLevel
{
    Minimal = 0,
    Diagnostic = 1,
    Full = 2
};

enum class WallMCObjective
{
    TotalSurfaceFlux = 0,
    WSputterPhysicalWall = 1,
    PhysicalWallFlux = 2
};

struct WallSurfaceMetadata
{
    int surface_type{-1};
    int surface_index{-1};
    double area_m2{0.0};
    double midpoint_r_m{0.0};
    double midpoint_z_m{0.0};
    double normal_r{0.0};
    double normal_z{0.0};
    double poloidal_s_m{0.0};
};

struct WallRunMetadata
{
    std::uint64_t random_seed{0};
    std::string setting_file;
    std::string code_version;
    std::string output_mode;
};

struct WallQoiSummary
{
    double estimate{0.0};
    double variance_of_sum{0.0};
    double standard_error{0.0};
    double ci95_low{0.0};
    double ci95_high{0.0};
    std::uint64_t under_resolved_strata{0};
    // every under-resolved stratum contributes <= 0.1% of the objective
    bool negligible_under_resolved_strata{false};
    bool uncertainty_is_valid{true};
};

struct WallImpactEvent
{
    int wall_id{-1};
    int surface_type{-1};
    int surface_index{-1};
    double energy_eV{0.0};
    double mu{0.0};
    double weight{0.0};

    int primary_source{0};
    int primary_species{0};
    int last_cx_source{0};
    bool has_last_cx{false};
    int last_cx_triangle{-1};
    int last_cx_b2_i{-1};
    int last_cx_b2_j{-1};
    double last_cx_r{0.0};
    double last_cx_z{0.0};
    double last_cx_energy_before_eV{0.0};
    double last_cx_energy_after_eV{0.0};
    double last_cx_local_ni_m3{0.0};
    double last_cx_local_Ti_eV{0.0};
    double path_length_from_last_cx_m{0.0};
    double ionization_optical_depth_from_last_cx{0.0};
    std::uint64_t surface_interactions_since_last_cx{0};
    bool charged_intermediate_since_last_cx{false};
    std::uint64_t neutral_neutral_collisions_since_last_cx{0};
    std::uint64_t neutral_D_collisions_since_last_cx{0};
    std::uint64_t neutral_D2_collisions_since_last_cx{0};
    double neutral_neutral_energy_change_since_last_cx_eV{0.0};
    double neutral_neutral_abs_energy_change_since_last_cx_eV{0.0};
    std::uint64_t cx_count{0};
    std::uint64_t history_id{0};
};

class WallImpactTracker
{
public:
    // ① 默认构造：尚未初始化
    WallImpactTracker() = default;

    // ② 一步到位构造（可选）
    WallImpactTracker(int nWall,
                      int nEbin, double E_min, double E_max,
                      int nAbin, double mu_min, double mu_max);

    // ③ 延迟初始化（推荐先默认构造，再在几何就绪时调用）
    bool init(int nWall,
              int nEbin, double E_min, double E_max,
              int nAbin, double mu_min, double mu_max);

    // ④ 若墙段数后续改变：可扩/缩容；preserve=true 时保留已有统计数据，否则清零
    bool resizeWalls(int nWall, bool preserve = false);
    void setSurfaceCounts(int physicalWallCount, int targetCount);
    void setSurfaceMetadata(const std::vector<WallSurfaceMetadata> &metadata);

    // ⑤ 清零当前所有统计（维度不变）
    void zero();

    // ⑥ 统计与 IO
    void setOutputOptions(WallH5OutputLevel level, int chunk_rows, int compression_level);
    void setMCObjective(WallMCObjective objective,
                        double high_energy_threshold_eV,
                        int minimum_nonzero_histories = 1);
    void setRunMetadata(const WallRunMetadata &metadata);
    void beginHistory(std::uint64_t history_id, int primary_source,
                      int primary_species = 0);
    void endHistory();
    bool loadYieldTable(const std::string &path);
    void accumulate(const WallImpactEvent &event);
    void accumulate(int wall_id, double E, double mu, double weight);
    void accumulate(double E, double mu, double weight) { accumulate(0, E, mu, weight); }
    void merge(const WallImpactTracker &other);
    void writeH5(const std::string &filename, const std::string &groupname) const;
    void writeQoiSummaryCsv(const std::string &filename) const;
    double Y_E(int i);
    double Y_A(int i);
    double Y_table(int i, int j);
    double yieldAt(double energy_eV, double theta_degrees) const;
    double flux3D(int wall_id, int energy_bin, int mu_bin) const;
    double historySumSq(int wall_id, int energy_bin, int mu_bin) const;
    double historyCrossProduct(int wall_a, int energy_a, int mu_a,
                               int wall_b, int energy_b, int mu_b) const;
    std::uint64_t historyCount() const { return history_count_; }
    double lastHistoryScore() const { return last_history_score_; }
    std::uint64_t lastHistoryObjectiveEventCount() const
    {
        return last_history_objective_event_count_;
    }
    std::uint64_t lastHistoryHighEnergyEventCount() const
    {
        return last_history_high_energy_event_count_;
    }
    double lastHistoryHighEnergyScore() const
    {
        return last_history_high_energy_score_;
    }
    double objectiveTotal() const;
    double stratifiedObjectiveVarianceOfSum() const;
    WallQoiSummary qoiSummary() const;
    double maxYield() const;
    const std::vector<double> &yieldEnergyGrid() const { return Y_E_; }
    const std::vector<double> &yieldAngleGrid() const { return Y_A_; }
    std::size_t nonzeroBinCount() const { return flux3D_.size(); }

private:
    struct LabeledBinKey
    {
        int label{0};
        std::uint64_t bin{0};

        bool operator==(const LabeledBinKey &other) const
        {
            return label == other.label && bin == other.bin;
        }
    };

    struct LabeledBinKeyHash
    {
        std::size_t operator()(const LabeledBinKey &key) const;
    };

    struct BinPairKey
    {
        std::uint64_t first{0};
        std::uint64_t second{0};

        bool operator==(const BinPairKey &other) const
        {
            return first == other.first && second == other.second;
        }
    };

    struct BinPairKeyHash
    {
        std::size_t operator()(const BinPairKey &key) const;
    };

    struct RunningMoments
    {
        std::uint64_t count{0};
        std::uint64_t nonzero_count{0};
        double sum{0.0};
        double sum_sq{0.0};
    };

    struct HistoryBinScore
    {
        std::uint64_t history_id{0};
        int sampling_stratum{0};
        std::uint64_t bin{0};
        double score{0.0};
    };

    // 维度与范围
    int NWALL_{0}, NBIN_E_{0}, NBIN_MU_{0};
    double E_MIN_{0}, E_MAX_{0}, MU_MIN_{0}, MU_MAX_{0};
    bool inited_{false};
    int physicalWallCount_{0};
    int targetCount_{0};
    std::vector<WallSurfaceMetadata> surfaceMetadata_;

    // 每段墙的直方图/总量：[NWALL][NBIN]
    std::vector<std::vector<double>> energyHist_;        // [NWALL][NBIN_E]
    std::vector<std::vector<double>> angleHist_;         // [NWALL][NBIN_MU]
    std::vector<double> totalFlux_;                      // [NWALL]
    std::vector<std::vector<double>> sputterEnergyHist_; // [NWALL][NBIN_E]
    std::vector<std::vector<double>> sputterAngleHist_;  // [NWALL][NBIN_MU]
    std::vector<double> totalSputter_;                   // [NWALL]

    // Canonical sparse wall x energy x mu tally and source decompositions.
    std::unordered_map<std::uint64_t, double> flux3D_;
    std::unordered_map<LabeledBinKey, double, LabeledBinKeyHash> flux3DByPrimarySource_;
    std::unordered_map<LabeledBinKey, double, LabeledBinKeyHash> flux3DByLastCxSource_;
    std::unordered_map<LabeledBinKey, double, LabeledBinKeyHash>
        flux3DBySamplingStratum_;

    // Each primary history is one independent sample.  Cross-products are
    // sparse because a history normally visits only a few wall bins.
    bool history_active_{false};
    std::uint64_t current_history_id_{0};
    int current_primary_source_{0};
    int current_primary_species_{0};
    int current_sampling_stratum_{0};
    std::unordered_map<std::uint64_t, double> current_history_bins_;
    std::uint64_t history_count_{0};
    double last_history_score_{0.0};
    double current_history_objective_score_{0.0};
    double current_history_high_energy_score_{0.0};
    std::uint64_t current_history_objective_event_count_{0};
    std::uint64_t current_history_high_energy_event_count_{0};
    double last_history_high_energy_score_{0.0};
    std::uint64_t last_history_objective_event_count_{0};
    std::uint64_t last_history_high_energy_event_count_{0};
    std::unordered_map<std::uint64_t, double> historySumSq_;
    std::unordered_map<BinPairKey, double, BinPairKeyHash> historyCrossProduct_;
    std::unordered_map<int, std::uint64_t> historyCountByPrimarySource_;
    std::unordered_map<LabeledBinKey, double, LabeledBinKeyHash>
        historySumSqByPrimarySource_;
    std::unordered_map<
        int, std::unordered_map<BinPairKey, double, BinPairKeyHash>>
        historyCrossProductByPrimarySource_;
    std::unordered_map<int, RunningMoments>
        objectiveMomentsBySamplingStratum_;
    std::vector<HistoryBinScore> historyBinScores_;

    std::vector<WallImpactEvent> events_;
    WallH5OutputLevel outputLevel_{WallH5OutputLevel::Diagnostic};
    WallMCObjective mcObjective_{WallMCObjective::TotalSurfaceFlux};
    double highEnergyThresholdEV_{216.0};
    int minimumNonzeroHistories_{1};
    int chunkRows_{65536};
    int compressionLevel_{4};
    WallRunMetadata runMetadata_;

    // 溅射产额表
    bool hasYield_{false};
    std::vector<double> Y_E_, Y_A_, Y_table_; // 行主序: iE*Y_A_.size()+jA

    // 工具
    int getEnergyBin(double E) const;
    int getAngleBin(double mu) const;
    std::uint64_t binKey(int wall_id, int energy_bin, int mu_bin) const;
    void decodeBinKey(std::uint64_t key, int &wall_id, int &energy_bin, int &mu_bin) const;
    static int findBracket(const std::vector<double> &v, double x);
    double interpYield(double E_eV, double theta_deg) const;
    double objectiveContribution(const WallImpactEvent &event) const;
};

// Owns one independent tally per execution thread.  Particle histories remain
// lock-free while they are accumulated; synchronization is only needed when a
// thread first registers and when the partial tallies are merged for output.
class ThreadLocalWallImpactTracker
{
public:
    bool init(int nWall,
              int nEbin, double E_min, double E_max,
              int nAbin, double mu_min, double mu_max);
    void setSurfaceCounts(int physicalWallCount, int targetCount);
    void setSurfaceMetadata(const std::vector<WallSurfaceMetadata> &metadata);
    void setOutputOptions(WallH5OutputLevel level, int chunk_rows,
                          int compression_level);
    void setMCObjective(WallMCObjective objective,
                        double high_energy_threshold_eV,
                        int minimum_nonzero_histories = 1);
    void setRunMetadata(const WallRunMetadata &metadata);
    bool loadYieldTable(const std::string &path);
    void zero();

    void beginHistory(std::uint64_t history_id, int primary_source,
                      int primary_species = 0);
    void endHistory();
    void accumulate(const WallImpactEvent &event);
    void accumulate(int wall_id, double energy_eV, double mu, double weight);

    void writeH5(const std::string &filename,
                 const std::string &groupname) const;
    void writeQoiSummaryCsv(const std::string &filename) const;
    WallImpactTracker mergedSnapshot() const;

    double Y_E(int i);
    double Y_A(int i);
    double Y_table(int i, int j);
    double yieldAt(double energy_eV, double theta_degrees) const;
    double lastHistoryScore();
    std::uint64_t lastHistoryObjectiveEventCount();
    std::uint64_t lastHistoryHighEnergyEventCount();
    double lastHistoryHighEnergyScore();
    double maxYield() const;

private:
    WallImpactTracker &localTracker() const;
    void configureTracker(WallImpactTracker &tracker) const;

    mutable std::mutex mutex_;
    mutable std::unordered_map<
        std::thread::id, std::unique_ptr<WallImpactTracker>>
        localTrackers_;
    mutable std::atomic<std::uint64_t> generation_{0};
    WallImpactTracker referenceTracker_;

    bool inited_{false};
    int nWall_{0};
    int nEbin_{0};
    int nAbin_{0};
    double energyMin_{0.0};
    double energyMax_{0.0};
    double muMin_{0.0};
    double muMax_{0.0};
    int physicalWallCount_{0};
    int targetCount_{0};
    std::vector<WallSurfaceMetadata> surfaceMetadata_;
    WallH5OutputLevel outputLevel_{WallH5OutputLevel::Diagnostic};
    WallMCObjective mcObjective_{WallMCObjective::TotalSurfaceFlux};
    double highEnergyThresholdEV_{216.0};
    int minimumNonzeroHistories_{1};
    int chunkRows_{65536};
    int compressionLevel_{4};
    std::string yieldTablePath_;
    WallRunMetadata runMetadata_;
};
