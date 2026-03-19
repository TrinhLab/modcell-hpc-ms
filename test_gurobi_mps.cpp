#include <iostream>
#include "gurobi_c++.h"

int main() {
    try {
        GRBEnv env = GRBEnv(true);
        env.start();
        
        GRBModel model = GRBModel(env);
        model.read("cases/ecoli-core/etoh.mps");
        
        std::cout << "SUCCESS: File read correctly" << std::endl;
        std::cout << "Variables: " << model.get(GRB_IntAttr_NumVars) << std::endl;
        std::cout << "Constraints: " << model.get(GRB_IntAttr_NumConstrs) << std::endl;
        
    } catch (GRBException &e) {
        std::cerr << "Gurobi error: " << e.getMessage() << std::endl;
        std::cerr << "Error code: " << e.getErrorCode() << std::endl;
        return 1;
    }
    
    return 0;
}
