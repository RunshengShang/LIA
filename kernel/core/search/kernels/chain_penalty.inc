// Close predecessor pairs repeatedly visit the same imbalance and extent.
// Cache the two terms separately and preserve the parent's addition order.
class ChainPenalty {
    static constexpr i64 table_size=8193;
    std::array<double,table_size> imbalance_,extent_;

public:
    ChainPenalty() {
        imbalance_.fill(-1.0);
        extent_.fill(-1.0);
    }

    double operator()(i64 imbalance,i64 extent) {
        double log_term,sqrt_term;
        if(imbalance<table_size){
            double& value=imbalance_[imbalance];
            if(value<0) value=0.30*std::log1p(double(imbalance));
            log_term=value;
        }else log_term=0.30*std::log1p(double(imbalance));
        if(extent<table_size){
            double& value=extent_[extent];
            if(value<0) value=0.035*std::sqrt(double(extent));
            sqrt_term=value;
        }else sqrt_term=0.035*std::sqrt(double(extent));
        return (0.35+log_term)+sqrt_term;
    }
};
