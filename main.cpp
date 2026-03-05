#include <gbwtgraph/minimizer.h>
#include <fstream>
#include <iostream>
#include <string>


using MinIdx  = gbwtgraph::DefaultMinimizerIndex;
using Key     = MinIdx::key_type;
using ValuesU = gbwtgraph::KmerIndex<Key, gbwtgraph::PositionPayload>::Values;
using Cell    = std::pair<Key, ValuesU>;


// depending on vg version, it is either .pos or .position, so I defined both. Not sure which one is valid on our servers
template <class V>
static inline auto pos_of(const V& v) -> decltype(v.pos) { return v.pos; }
template <class V>
static inline auto pos_of(const V& v) -> decltype(v.position) { return v.position; }

static std::string key64_to_kmer_string(const gbwtgraph::Key64& key, size_t k) {
    std::string s;
    s.resize(k);

    // packed bits are usually stored in key.key (uint64_t)
    uint64_t x = key.key;

    // in gbwtgraph encoding, lowest 2 bits are the last base (or first base)
    // direction depends on how encode() is implemented.
    // we'll print in the same order as vg usually encodes: left-to-right.
    for (size_t i = 0; i < k; ++i) {
        uint64_t code = (x >> (2 * (k - 1 - i))) & 0x3;
        s[i] = gbwtgraph::KmerEncoding::PACK_TO_CHAR[code];
    }
    return s;
}

static void query_kmer_string(MinIdx& idx, const std::string& kmer) {
    if (kmer.size() != idx.k()) {
        std::cerr << "kmer length mismatch: got " << kmer.size()
                  << " expected " << idx.k() << "\n";
        return;
    }

    MinIdx::key_type key = MinIdx::key_type::encode(kmer);
    MinIdx::minimizer_type q{};
    q.key = key;
    q.hash = key.hash();
    q.offset = 0;
    q.is_reverse = false;

    auto hits = idx.find(q); // (ptr, count)

    std::cout << "query kmer=" << kmer
              << " hash=" << q.hash
              << " found kmer=" << key64_to_kmer_string(q.key, idx.k())
              << " occ=" << hits.second
              << "\n";

    for (size_t i = 0; i < hits.second; ++i) {
        auto p = pos_of(hits.first[i]);   // hits.first[i] is PositionPayload in build
        std::cout << "  node=" << p.id()
                  << " off=" << p.offset()
                  << " rev=" << (p.is_rev() ? 1 : 0)
                  << "\n";
    }
}

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "usage: dummy_index <hprc.chr22.vg.m64.withzip.min>\n"; return 1; }

    MinIdx idx;
    std::ifstream in(argv[1], std::ios::binary);
    idx.deserialize(in);

    query_kmer_string(idx, "ACACCAGGGGAGATGCGTCCTGGAAGCCC");

    size_t mcount=0, total=0;

    // return 0;

    idx.for_each_minimizer([&](const Cell& cell) -> bool {
        const Key& key = cell.first;
        ++mcount;

        // re-query the index by key WITHOUT touching the union Values (vg team did shitty job on struct defs)
        MinIdx::minimizer_type q{};
        q.key = key;
        q.hash = key.hash();
        auto hits = idx.find(q);

        std::cout << "MIN " << mcount << " hash=" << key.hash() << " kmer=" << key64_to_kmer_string(q.key, idx.k())
                  << " occ=" << hits.second << "\n";

        for (size_t i=0;i<hits.second;i++) {
            auto p = pos_of(hits.first[i]);
            std::cout << "  node=" << p.id()
                      << " off=" << p.offset()
                      << " rev=" << (p.is_rev()?1:0) << "\n";
            ++total;
        }
        std::cout << "\n";
        return true;
    });

    std::cout << "done minimizers=" << mcount << " hits=" << total << "\n";
}


// // bu kod copy-pase vg'den ama gerçekten minimizer ı buluyor mu bilmiyorum
// std::vector<MinimizerMapper::Minimizer> MinimizerMapper::find_minimizers(const std::string& sequence, Funnel& funnel) const {

//     std::vector<Minimizer> result;
 
//     std::vector<std::tuple<MinimizerIndex::minimizer_type, size_t, size_t>> minimizers = this->minimizer_index.minimizer_regions(sequence);
//     for (auto& m : minimizers) {
//         double score = 0.0;
//         MinimizerIndex::multi_value_type hits = this->minimizer_index.find(get<0>(m));
//         if (hits.second > 0) {
//             if (hits.second <= this->hard_hit_cap) {
//                 score = base_score - std::log(hits.second);
//             } else {
//                 score = 1.0;
//             }
//         }
        
//         // Length of the match from this minimizer or syncmer
//         int32_t match_length = this->k;
//         // Number of candidate kmers that this minimizer is minimal of
//         int32_t candidate_count = this->uses_syncmers ? 1 : this->w;
//         auto& value = std::get<0>(m);
//         size_t agglomeration_start = std::get<1>(m);
//         size_t agglomeration_length = std::get<2>(m);
//         if (this->uses_syncmers) {
//             // The index says the start and length are 0. Really they should be where the k-mer is.
//             // So start where the k-mer is on the forward strand
//             agglomeration_start = value.is_reverse ? (value.offset - (match_length - 1)) : value.offset;
//             // And run for the k-mer length
//             agglomeration_length = match_length;
//         }
        
//         result.push_back({ value, agglomeration_start, agglomeration_length, hits,
//                             match_length, candidate_count, score });
//     }

//     // Make sure everything is sorted by read start position.
//     // TODO: Can we drop this guarantee and avoid this sort to speed things up?
//     std::sort(result.begin(), result.end(), [&](const Minimizer& a, const Minimizer& b) {
//         return a.forward_offset() < b.forward_offset();
//     });
    
//     if (this->track_provenance) {
//         // Record how many we found, as new lines.
//         // They are going to be numbered in score order, not read order. Probably...
//         funnel.introduce(result.size());
//     }

//     return result;
// }
