#ifndef CONNECT_H
#define CONNECT_H

#include "DataTypes.h"

class Connect{
private:
    int fNState;
    int fNShape;
    int fOrder;
    int fIndex;
    int fSequenceNumber;

    /// @brief Solution
    VecDouble fSolution;
    /// @brief Solution for the previous time/load step
    VecDouble fPrevSolution;
    /// @brief Solution first time derivative
    VecDouble fDTimeSolution;
    /// @brief Solution second time derivative
    VecDouble fDDTimeSolution;
        /// @brief Nodal mesh velocity
    VecDouble fMeshVelocity;
    /// @brief Nodal Arlequin weight function
    REAL    fWeightFunction;
    /// @brief Nodal Arlequin previous time step weight funtion
    REAL    fPrevWeightFunction;

public:
    Connect(int nstate, int nshape, int order, int index, int seqnum);
    // void CreateConnections();

    void AllocateTimeDerivatives();

    int GetNStateVariables(){
        return fNState;
    };

    int GetNShapeFunctions(){
        return fNShape;
    };

    int GetOrder(){
        return fOrder;
    };

    int Index(){
        return fIndex;
    };

    int GetSequenceNumber(){
        return fSequenceNumber;
    };

    void SetSequenceNumber(int seqnum){
        fSequenceNumber = seqnum;
    };

    /// @brief Sets the solution
    /// @param istate state variable index
    /// @param sol solution
    void SetSolution(int istate, REAL sol, int ishape = 0);

    /// @brief Increments the solution of a given state variable
    /// @param istate state variable index
    /// @param sol increment
    void IncrementSolution(int istate, REAL sol, int ishape = 0);

    /// @brief Returns a vector with all solutions
    /// @return Solution vector
    VecDouble &Solution() {
        return fSolution;
    }
    
    /// @brief Returns the previous time/load step solution 
    /// @return Previous time/load step solution vector
    VecDouble &PrevSolution() {
        return fPrevSolution;
    }

    /// @brief Returns the solution of a given state variable
    /// @param istate state variable index
    /// @return solution
    /// @param ishape shape function index inside the connect (DOFs are stored shape-major)
    REAL GetSolution(int istate, int ishape = 0) const {
        return fSolution[ishape*fNState + istate];
    }

    /// @brief Returns the nodal solution of a given state variable in the previous time/load step
    /// @param istate state variable index
    /// @return solution
    REAL GetPreviousSolution(int istate, int ishape = 0) const {
        return fPrevSolution[ishape*fNState + istate];
    }
    void SetPreviousSolution(int istate, REAL val, int ishape = 0);

    /// @brief Returns the solution first time derivative of a given state variable
    /// @param istate state variable index
    /// @return solution first time derivative
    REAL GetDSolutionDTime(int istate, int ishape = 0) const {
        return fDTimeSolution[ishape*fNState + istate];
    }
    VecDouble &SolutionDTime(){
        return fDTimeSolution;
    }
    void SetDSolutionDTime(int istate, REAL val, int ishape = 0);

    /// @brief Returns the solution second time derivative of a given state variable
    /// @param istate state variable index
    /// @return solution second time derivative
    REAL GetDSolutionDDTime(int istate, int ishape = 0) const {
        return fDDTimeSolution[ishape*fNState + istate];
    }
    VecDouble &SolutionDDTime(){
        return fDDTimeSolution;
    }
    void SetDSolutionDDTime(int istate, REAL val, int ishape = 0);


    //.........................Mesh Velocity functions..........................
    /// Sets the node mesh velocity
    /// @param double* mesh velocity
    void setMeshVelocity(VecDouble &u);
    void setMeshVelocityComponent(int dir,REAL u);

    /// Gets the node mesh velocity
    /// @param int direction @return mesh velocity component
    REAL getMeshVelocity(int dir) const {
        return fMeshVelocity[dir];
    }
   
    //............................Arlequin functions............................
    /// Sets the nodal energy weight function value
    /// @param REAL weight function value
    void setWeightFunction(REAL val);

    /// Gets the nodal energy weight function value
    /// @return weight function value
    REAL getWeightFunction() const {
        return fWeightFunction;
    };
    REAL getPreviousWeightFunction() const {
        return fPrevWeightFunction;
    };
};

#endif // CONNECT_H