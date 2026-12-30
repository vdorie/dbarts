#ifndef R_INTERFACE_BARTCORE_HPP
#define R_INTERFACE_BARTCORE_HPP

// internal bridge to the generalized core (bartcore/). Every entry declared
// here is registered through GuardedEntry (R_interface_exceptions.hpp), so a
// C++ exception escaping one is raised as an R error; a body need not catch
// unless it acts between the failure and the raise.

#include <external/Rinternals.h> // SEXP

extern "C" {

SEXP bartcore_create(SEXP control, SEXP model, SEXP data, SEXP family,
                     SEXP active, SEXP tooFewUnits);
SEXP bartcore_createDataHandle(SEXP control, SEXP data,
                               SEXP leafCovariateColumns);
SEXP bartcore_createFromHandle(SEXP control, SEXP model, SEXP data,
                               SEXP handle, SEXP trainRows, SEXP testRows,
                               SEXP family, SEXP columns);
SEXP bartcore_setCounts(SEXP ptr, SEXP counts);
SEXP bartcore_setCategoryOffset(SEXP ptr, SEXP offset);
SEXP bartcore_setCategoryTestOffset(SEXP ptr, SEXP offset);
SEXP bartcore_setForestBasis(SEXP ptr, SEXP forest, SEXP basis,
                             SEXP updateBasisScale, SEXP test_basis);
SEXP bartcore_setTestBases(SEXP ptr, SEXP bases);
SEXP bartcore_setForestWeights(SEXP ptr, SEXP forest, SEXP weights);
SEXP bartcore_setActiveRows(SEXP ptr, SEXP active, SEXP updateScale,
                            SEXP updateStandardization, SEXP tooFewUnits);
SEXP bartcore_numForests(SEXP ptr);
SEXP bartcore_categoryCounts(SEXP ptr);
SEXP bartcore_numTestObservations(SEXP ptr);
SEXP bartcore_numTreesInForest(SEXP ptr, SEXP forest);
SEXP bartcore_getForestAmplitudes(SEXP ptr, SEXP forest);
SEXP bartcore_getForestFits(SEXP ptr, SEXP forest);
SEXP bartcore_getFitsWithoutOffset(SEXP ptr);
SEXP bartcore_getVariance(SEXP ptr, SEXP test);
SEXP bartcore_getLeafPrior(SEXP ptr, SEXP forest);
SEXP bartcore_setLeafPrior(SEXP ptr, SEXP forest, SEXP namedSd);
SEXP bartcore_setForestK(SEXP ptr, SEXP k);
SEXP bartcore_setForestSd(SEXP ptr, SEXP forest, SEXP sd);
SEXP bartcore_setForestCoefficient(SEXP ptr, SEXP forest, SEXP held,
                                   SEXP df, SEXP sd);
SEXP bartcore_setForestTreePrior(SEXP ptr, SEXP forest, SEXP base,
                                 SEXP power);
SEXP bartcore_getForestVariableCounts(SEXP ptr, SEXP forest);
SEXP bartcore_run(SEXP ptr, SEXP numBurnIn, SEXP numSamples, SEXP callback,
                  SEXP numCallbackValues, SEXP callbackChannels, SEXP keepFits,
                  SEXP layout);
SEXP bartcore_runWithCallback(SEXP ptr, SEXP numBurnIn, SEXP numSamples,
                              SEXP results, SEXP callback, SEXP rho);
SEXP bartcore_setMonotoneCountHooks(SEXP slowSeconds, SEXP failNextCount,
                                    SEXP interruptAfterPolls);
/// Test-only: arms a one-shot allocation failure in the next test-store build.
SEXP bartcore_setTestStoreHooks(SEXP failNextBuild);
/// Test-only: arms the sweep check to report a quantity at a chain and sweep.
SEXP bartcore_setSweepCheckHook(SEXP quantity, SEXP chain, SEXP sweep,
                                SEXP grow);
SEXP bartcore_allWithin(SEXP x, SEXP lower, SEXP upper);
SEXP bartcore_setOffset(SEXP ptr, SEXP offset, SEXP updateScale);
SEXP bartcore_setResponse(SEXP ptr, SEXP y, SEXP updateScale,
                          SEXP status);
SEXP bartcore_setSigma(SEXP ptr, SEXP sigma);
SEXP bartcore_setData(SEXP ptr, SEXP data, SEXP updateCutPoints,
                      SEXP updateScale, SEXP updateStandardization,
                      SEXP active, SEXP tooFewUnits);
SEXP bartcore_getColumnFlags(SEXP ptr);
SEXP bartcore_setTestPredictor(SEXP ptr, SEXP x_test);
SEXP bartcore_setTestOffset(SEXP ptr, SEXP offset_test);
SEXP bartcore_linkTestOffset(SEXP ptr, SEXP change);
SEXP bartcore_setTestPredictorAndOffset(SEXP ptr, SEXP x_test,
                                        SEXP offset_test);
SEXP bartcore_setWeights(SEXP ptr, SEXP weights, SEXP updateScale,
                         SEXP updateStandardization, SEXP tooFewUnits);
SEXP bartcore_setPredictor(SEXP ptr, SEXP data, SEXP x, SEXP forceUpdate,
                           SEXP updateCutPoints, SEXP updateStandardization,
                           SEXP tooFewUnits);
SEXP bartcore_updatePredictor(SEXP ptr, SEXP data, SEXP x, SEXP columns,
                              SEXP forceUpdate, SEXP updateCutPoints,
                              SEXP updateStandardization,
                              SEXP tooFewUnits);
SEXP bartcore_updatePredictorPerObservation(SEXP ptr, SEXP data, SEXP x,
                                            SEXP column);
SEXP bartcore_updatePredictorPerObservationJointly(SEXP ptrs, SEXP datas,
                                                   SEXP x, SEXP columns);
SEXP bartcore_setCutPoints(SEXP ptr, SEXP cutPoints, SEXP columns,
                           SEXP currentPredictors, SEXP splits);
SEXP bartcore_getSigmas(SEXP ptr);
SEXP bartcore_getShape(SEXP ptr);
SEXP bartcore_getLatentStepCounts(SEXP ptr);
SEXP bartcore_setLatentMethod(SEXP ptr, SEXP method);
SEXP bartcore_setLatentTestSettings(SEXP ptr, SEXP widen, SEXP regionScale,
                                    SEXP stepKeep);
SEXP bartcore_setGammaRowTestSettings(SEXP ptr, SEXP leastTotal, SEXP excess);
SEXP bartcore_getGammaBlockCounts(SEXP ptr);
SEXP bartcore_leafCovariateInfiniteMessage(SEXP data, SEXP column, SEXP row);
SEXP bartcore_isValidPointer(SEXP ptr);
SEXP bartcore_flatSets(SEXP ptr);
SEXP bartcore_clearFlatSets(SEXP ptr);
SEXP bartcore_flatSigma(SEXP ptr);
SEXP bartcore_keptDraws(SEXP ptr);
SEXP bartcore_setKeptDraws(SEXP ptr, SEXP draws);
SEXP bartcore_clearFlatSigma(SEXP ptr);
SEXP bartcore_getLatents(SEXP ptr, SEXP result);
SEXP bartcore_drawLatents(SEXP family, SEXP fit, SEXP y, SEXP weights,
                          SEXP offset, SEXP sigma, SEXP shape,
                          SEXP ordinalThresholds, SEXP df, SEXP widen);
SEXP bartcore_workingResponse(SEXP family, SEXP latent, SEXP y, SEXP weights,
                              SEXP offset, SEXP shape);
SEXP bartcore_predict(SEXP ptr, SEXP x_test, SEXP offset_test,
                      SEXP n_threads, SEXP current, SEXP combineChains);
SEXP bartcore_predictPerForest(SEXP ptr, SEXP x_test, SEXP offset_test,
                               SEXP n_threads, SEXP current,
                               SEXP combineChains);
/// Test-only: the last replay's fan-out, list(resolved, n.workers, worker).
SEXP bartcore_lastPredictPartition(void);
/// Test-only: overrides the replay's traversal cutoff; 0 restores the derived
/// one. Returns the value it replaced.
SEXP bartcore_setPredictParallelCutoff(SEXP cutoff);
/// Test-only: the last test-fit routing, list(n.rows, n.workers).
SEXP bartcore_lastTestFitPartition(void);
/// Test-only: per predictor, whether the store keeps it in rank-bitmap
/// storage.
SEXP bartcore_columnStorageIsSparse(SEXP ptr);
SEXP bartcore_getTrees(SEXP ptr, SEXP chainNums, SEXP sampleNums,
                       SEXP treeNums, SEXP current, SEXP newdata,
                       SEXP trainingData, SEXP forest);
SEXP bartcore_storeState(SEXP ptr);
SEXP bartcore_setState(SEXP ptr, SEXP state, SEXP currentPredictors,
                       SEXP adoptStoreCapacity, SEXP force, SEXP levelOrder);
SEXP bartcore_installForests(SEXP ptr, SEXP donorState, SEXP samples,
                             SEXP currentPredictors, SEXP force, SEXP maps);
SEXP bartcore_anchor(SEXP ptr, SEXP record);
SEXP bartcore_derivedRecords(SEXP ptr, SEXP withGrids);
SEXP bartcore_sampleTreesFromPrior(SEXP ptr);
SEXP bartcore_sampleLeafParametersFromPrior(SEXP ptr);
SEXP bartcore_sampleVarianceForestFromPrior(SEXP ptr);
SEXP bartcore_sampleHyperparametersFromPrior(SEXP ptr,
                                             SEXP maxForestAttempts);
SEXP bartcore_growFromRoot(SEXP ptr, SEXP numSweeps);
SEXP bartcore_printTrees(SEXP ptr, SEXP chainNums, SEXP sampleNums,
                         SEXP treeNums);
SEXP bartcore_setControl(SEXP ptr, SEXP control);
SEXP bartcore_setModel(SEXP ptr, SEXP model, SEXP data, SEXP control);
SEXP bartcore_setModelForests(SEXP ptr, SEXP model, SEXP data, SEXP control,
                              SEXP bases, SEXP powers, SEXP leafPrior);
SEXP bartcore_setFittingLeafPrior(SEXP ptr, SEXP model);
SEXP bartcore_setMoveSettings(SEXP ptr, SEXP control, SEXP model);
SEXP bartcore_getSumsOfSquaredResiduals(SEXP ptr);

}

#endif // R_INTERFACE_BARTCORE_HPP
