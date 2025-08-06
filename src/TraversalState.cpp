#include "TraversalState.hpp"

// almost identical to bifrost example see: https://github.com/pmelsted/bifrost/blob/master/doc/snippets/test.cpp

// TraversalState inherits from CCDBG_Data_t and CDBG_Data_t
class TraversalState : public CCDBG_Data_t<TraversalState>, CDBG_Data_t<TraversalState> {
    
    public:
        TraversalState(): b(INITIAL) {}

        void clear(const UnitigMap<TraversalState> um_dest){
            reset();
        }
        void clear(const UnitigColorMap<TraversalState> um_dest){
            reset();
        }

        void concat(const UnitigMap<TraversalState>& um_dest, const UnitigMap<TraversalState>& um_src){
            reset();
        }
        void concat(const UnitigColorMap<TraversalState>& um_dest, const UnitigColorMap<TraversalState>& um_src){
            reset();
        }

        void extract(const UnitigMap<TraversalState>& um_src, bool last_extraction){
            reset();
        }
        void extract(const UnitigColors* uc_dest, const UnitigColorMap<TraversalState>& um_src, const bool last_extraction){
            reset();
        }

        void merge(const UnitigMap<TraversalState>& um_dest, const UnitigMap<TraversalState>& um_src){
            reset();
        }

        void merge(const UnitigColors& uc_dest, const UnitigColorMap<TraversalState>& um_dest, const const_UnitigColorMap<TraversalState> & um_src){
            reset();
        }

        string toString() const{
            if(is_visited()) return string("visited");
            if(is_seen()) return string("seen");
            return string("initial");
        }

        // States
        inline void set_visited() { b = VISITED; }
        inline void set_seen() { b = SEEN; }
        inline void reset() { b = INITIAL; }

        inline bool is_visited() const { return (b == VISITED); } // return if b is "visited"
        inline bool is_not_visited() const { return !is_visited(); }

        inline bool is_seen() const { return (b == SEEN); }
        inline bool is_not_seen() const { return !is_seen(); }

    private:
        
    const static uint8_t INITIAL = 0x0;
    const static uint8_t VISITED = 0x1;
    const static uint8_t SEEN = 0x2;

    uint8_t b;
};