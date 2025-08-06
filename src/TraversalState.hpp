/*
 * TraversalState.hpp
 *
 * This header defines the TraversalState class, which is designed to be used as
 * custom data associated with unitigs in a Bifrost graph (ColoredCDBG).
 * It allows tracking the state of each unitig during graph traversal algorithms,
 * such as Breadth-First Search (BFS) or Depth-First Search (DFS).
 * The possible states are:
 * - INITIAL: The default state, not yet touched by the algorithm.
 * - SEEN: The unitig has been discovered but not yet fully processed (e.g., added to a queue).
 * - VISITED: The unitig has been fully processed by the algorithm.
 */

#ifndef TRAVERSALSTATE_HPP_
#define TRAVERSALSTATE_HPP_

#include <bifrost/ColoredCDBG.hpp>

class TraversalState : public CCDBG_Data_t<TraversalState>, CDBG_Data_t<TraversalState> {
    
public:
    TraversalState() : b(INITIAL) {}
    
    void clear(const UnitigMap<TraversalState>& um_dest) {
        reset();
    }

    void clear(const UnitigColorMap<TraversalState>& um_dest) {
        reset();
    }

    void concat(const UnitigMap<TraversalState>& um_dest, const UnitigMap<TraversalState>& um_src) {
        reset();
    }

    void concat(const UnitigColorMap<TraversalState>& um_dest, const UnitigColorMap<TraversalState>& um_src) {
        reset();
    }

    void extract(const UnitigMap<TraversalState>& um_src, bool last_extraction) {}

    void extract(const UnitigColors* uc_dest, const UnitigColorMap<TraversalState>& um_src, const bool last_extraction) {}

    void merge(const UnitigMap<TraversalState>& um_dest, const UnitigMap<TraversalState>& um_src);

    void merge(const UnitigColors& uc_dest, const UnitigColorMap<TraversalState>& um_dest, const const_UnitigColorMap<TraversalState> & um_src);

    string serialize (const const_UnitigMap<TraversalState> &um_src) const{
            switch (b) {
                case VISITED:   return "ts:A:V";
                case SEEN:      return "ts:A:S";
                default:        return "";
            }
        }
    string serialize (const const_UnitigColorMap<TraversalState> &um_src) const{
        switch (b) {
            case VISITED:   return "ts:A:V";
            case SEEN:      return "ts:A:S";
            default:        return "";
        }
    }

    std::string toString() const {
        if (is_visited()) return std::string("visited");
        if (is_seen()) return std::string("seen");
        return std::string("initial");
    }

    inline void set_visited() { b = VISITED; }
    inline void set_seen() { b = SEEN; }
    inline void reset() { b = INITIAL; }

    inline bool is_visited() const { return (b == VISITED); }
    inline bool is_not_visited() const { return !is_visited(); }

    inline bool is_seen() const { return (b == SEEN); }
    inline bool is_not_seen() const { return !is_seen(); }

    inline bool is_initial() const { return (b == INITIAL); }

private:
    const static uint8_t INITIAL = 0x0;
    const static uint8_t VISITED = 0x1;
    const static uint8_t SEEN    = 0x2;

    uint8_t b;
};

#endif