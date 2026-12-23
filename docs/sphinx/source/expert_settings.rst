Expert Settings
===============

.. warning::
   These settings are for tests of GEMS3K. Do not change them. Use the default value.

Each setting switches a correctness fix or a speed tuning on or off, or sets an internal limit.
The settings are separate so that a test can check each mechanism alone.
A project file keeps a setting only if its value is not the default.
The same list is in the GEMS3K
`advanced settings <https://github.com/gemshub/GEMS3K/blob/master/Docs/SOLVER-ADVANCED-SETTINGS.md>`_.

The settings that a user can change are on the page :doc:`solver_settings`.
See :ref:`project-file-settings` for how to put a setting in a project file.


Finish and acceptance of a result (Optima)
------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - Setting
     - Default
     - What it does
   * - ``pa_OptimaFinish``
     - 1 (on)
     - Optima can stop just short of convergence. Then a final step finishes the calculation on the phases that Optima found.
   * - ``pa_OptimaFinishFirst``
     - 1 (on)
     - After a stuck calculation fails, the solver runs the finishing step on the stop point first. It keeps that result if no phase tends to form.
   * - ``pa_OptimaFinishStall``
     - 15 (on)
     - The finishing step stops after this number of steps without progress.
   * - ``pa_OptimaLevelFinish``
     - 2 (on)
     - The leveled start of a cold-start calculation can hold mixed phases. Then the finishing step first runs on that start. With 2, in the quick first try a finished start goes almost directly to the check that no missing phase can form. The value 1 does not do this.
   * - ``pa_OptimaTpdAccept``
     - 1e-6 (on)
     - Accepts a result that is not fully converged. A direct check must show that no missing phase must be present (within this tolerance).
   * - ``pa_OptimaTpdVeto``
     - 1 (on)
     - The direct check of ``pa_OptimaTpdAccept`` cannot overrule the phase stability check. This is for a mixed phase that the direct check cannot test, for example a water phase that is gone.
   * - ``pa_OptimaCollapseCheck``
     - 1 (on)
     - The check of a result judges a phase that disappeared by its pure species. A phase that must come back is then not accepted as absent. A pure solid below the presence limit (``pa_DS``) is judged by its chemical potential. A water phase that has almost vanished is judged as absent.
   * - ``pa_OptimaTwinReadmit``
     - 1 (on)
     - The solver can switch off a mixed phase because a copy of it took over. After the calculation, the solver tries the phase again if the phase stability check says that it must form.
   * - ``pa_OptimaTwinLabel``
     - 2 (on)
     - Two copies of one solid solution can be present at two different compositions. After an Optima calculation, each composition goes into the copy whose major end-members (class M) it holds most. This is done only when the two copies have the same species, standard energies, limits and mixing parameters. G does not change. 2 = also when only one copy is present. 1 = only when both copies are present. 0 = off.
   * - ``pa_OptimaCopySwap``
     - 1 (on)
     - A solid solution can have two copies with the same end-members and standard energies. When one copy holds the phase and the other is absent, Optima moves the amounts to the other copy and solves again once. The result with the lower G stays. 0 = off.
   * - ``pa_OptimaTpdReseed``
     - 1 (on)
     - A solid solution can hold almost nothing but lower G at a different composition. Then Optima puts a small amount of it at that composition and solves again. Optima also does this for a solid solution with two copies if one copy is inside its miscibility gap. If the calculation fails, Optima tries up to two more times with a different start. The result with the lower G stays. 0 = off.
   * - ``pa_OptimaFinishPolish``
     - 1 (on)
     - A result from the final finish step gets one short Optima solve (at most 100 iterations) from that point. Optima keeps the new result only if it converges. 0 = off.
   * - ``pa_OptimaTraceRespread``
     - 1 (on)
     - After the calculation, an element that only the floor amounts of its species hold gets its real amount back.
   * - ``pa_OptimaWaterKeep``
     - 2 (on)
     - The value 1 keeps a converged result when the new try with more water fails.
   * - ``pa_OptimaFinishSkip``
     - 1e-6 (on)
     - Optima can finish with some species at trace level. The final step then does not run if those species are already at their best amounts. The check compares their energy slopes with this value. 0 = off.
   * - ``pa_OptimaPolishGiveUp``
     - 10 (on)
     - Optima. The short solve after the Optima finish stops when its optimality error does not halve in this number of steps. The finish result is then kept. 0 = off.
   * - ``pa_OptimaDenseRetry``
     - 1 (on)
     - Optima modes, with ``pa_OptimaLowRankSolve`` 1. The solver checks each answer. If a phase that can form is supersaturated, or a solution phase has a composition with a lower G, the answer is not the minimum. Then the solver calculates the call again from a cold start without the low-rank method. It keeps the answer with the lower G. Set 0 to stop this check.
   * - ``pa_OptimaTailTraceTpd``
     - 1 (on)
     - When the solver takes a stop point as the result, it also checks a mixed solid with only a trace amount for phase stability. If that solid can form, the stop point is not the result. 0 = it checks only a mixed solid that is absent.
   * - ``pa_OptimaHelperTol``
     - 1e-8 (on)
     - An Optima call that serves the GEMS3K IPM solver (its finish, its rescue, the Optima leg of HOP and SHP) converges at least to this tolerance, also when ``pa_OptimaTol`` is larger. The value 0 uses ``pa_OptimaTol`` for all Optima calls.
   * - ``pa_OptimaKeepMassCheck``
     - 1 (on)
     - An Optima answer replaces the earlier answer only if it keeps the mass balance. This applies to the finish of the GEMS3K IPM solver, the Optima leg of HOP and SHP, and the trial of an absent solid solution. The check uses the largest element error, divided by the tolerance of that element. An answer fails when this value is above 1 and above the value of the earlier answer. The earlier answer is then kept. 0 = off: a lower G is enough.
   * - ``pa_OptimaRescaleRepair``
     - 1 (on)
     - Optima, return to external units (``pa_DG``). When this step alone puts an element just outside its balance tolerance, by rounding, the amounts are projected back onto the element totals. 0 = off.
   * - ``pa_OptimaReuse``
     - 1 (on)
     - Optima. A second update at the same amounts keeps the results of the first update. The answer is the same bit by bit. 0 = off.


Line search and curvature (Optima)
----------------------------------

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - Setting
     - Default
     - What it does
   * - ``pa_OptimaLineSearch``
     - 1.5
     - A step can make the result worse by more than this factor. Then the solver tries a shorter step.
   * - ``pa_OptimaLSStallEscape``
     - 10 (on)
     - Shorter steps can fail this number of times in a row. Then the solver takes one full step.
   * - ``pa_OptimaLSRejectWorse``
     - 0 (off)
     - If a shorter step does not help, the solver uses the full step.
   * - ``pa_OptimaLSWarmTrials``
     - 5 (on)
     - In a warm calculation (SOP, SHP), the line search tries at most this number of step lengths.
   * - ``pa_PhaseHessianFloor``
     - 0.01 (on)
     - Keeps the curvature of mixed phases in a good range.
   * - ``pa_OptimaFDHessian``
     - 1 (on)
     - Calculates a more exact curvature for non-ideal phases. This costs more time.
   * - ``pa_OptimaFDHessianDelay``
     - 0
     - Uses the cheaper approximate curvature for this number of first iterations.
   * - ``pa_OptimaMoleFracHessian``
     - 0 (off)
     - Uses a more exact curvature for ideal mixed phases.
   * - ``pa_OptimaFloorCurvature``
     - 3 (on)
     - Uses the exact curvature of the logarithm term for each species in a mixed phase. The numerical estimate is too low for very small amounts.
   * - ``pa_OptimaFDPureSkip``
     - 1 (on)
     - The solver sets the curvature of a pure phase to exactly zero. It does not calculate an activity.
   * - ``pa_OptimaPartialPivLU``
     - 80 (on)
     - Optima uses a faster method for its linear equations when there are at least this number of equations.
   * - ``pa_OptimaLSSkipHessian``
     - 1 (on)
     - Optima calculates only the error at a trial point of the line search. It calculates the full derivatives only at the point that it accepts. This makes each iteration faster. 0 = off.
   * - ``pa_OptimaExactActivity``
     - 1 (on)
     - Optima takes the derivatives of the activity coefficients from the activity model itself, not from small trial changes. This applies to the Pitzer, SIT, Helgeson and Davies aqueous models and to the ideal, Guggenheim, Redlich-Kister, regular, Van Laar and Berman solution models. Above an ionic strength of 100 molal, Optima uses trial changes. 2 = exact derivatives for all aqueous species. 0 = off.
   * - ``pa_OptimaJumpAhead``
     - 1 (on)
     - Two successive steps of the Optima solver can point in the same direction and become shorter at a steady ratio. Then the solver tries one longer step. It does not try the step if an amount would go past its limit. It keeps the step only if the error becomes smaller. 0 = off.
   * - ``pa_OptimaLowRankSolve``
     - 1 (on)
     - Optima modes. In each iteration, the solver splits the matrix into its diagonal and a small number of columns, and solves a small system. This is faster for large aqueous phases. When a phase is almost gone, the result can be a different set of phases; ``pa_OptimaDenseRetry`` finds most of these answers. 0 = the solver uses the full matrix.
   * - ``pa_OptimaIdealExact``
     - 1 (on)
     - Optima solver. A present ideal solid solution or ideal gas mixture gets its exact Hessian column. Finite differences are not used for it. 0 = off.
   * - ``pa_OptimaSolutionSecant``
     - 1 (on)
     - Optima solver. An end-member near zero in a solid solution with exact derivatives gets its Hessian column from the model of its phase only. A full activity calculation is not used for it. 0 = off.
   * - ``pa_OptimaLSWarm``
     - 1 (on)
     - Optima, plain warm call (SOP). 1 = the line search (``pa_OptimaLineSearch``) also runs on these calls. 0 = it does not: this saves evaluations when each call changes little, as in transport steps, but gives wrong answers when a call changes much, as in a phase-diagram sweep. Cold calls, trial calls and the Optima legs that start from the GEMS3K IPM solver keep the line search.


First solve and cold start (Optima)
-----------------------------------

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - Setting
     - Default
     - What it does
   * - ``pa_OptimaFastFirst``
     - 60 (on)
     - A cold calculation (AOP) first tries a quick solve with full steps. If the quick solve does not end well, the normal calculation runs from the same start.
       If the quick solve ends OK and the normal calculation still runs, GEMS3K keeps the result with the lower energy.
   * - ``pa_OptimaFastFrozen``
     - 3 (on)
     - The quick first try stops when this number of steps in a row change almost nothing.
   * - ``pa_OptimaFastDiverge``
     - 10 (on)
     - The quick first try stops when its energy jumps far above the start and its error does not improve by this factor.
   * - ``pa_OptimaFastRises``
     - 10 (on)
     - The quick first try stops after this number of steps where the energy rises by more than 1 %. Then the full calculation runs.
   * - ``pa_OptimaFastCollapse``
     - 1000 (on)
     - The quick first try stops at once when its energy is more than this number of times its start value.
   * - ``pa_OptimaFastAcceptCut``
     - 1 (on)
     - The quick first try can use all its iterations and still end OK.
   * - ``pa_OptimaDimReduceTol``
     - 10
     - Sets how many species the first guess of "important species" includes. A larger value includes more species.
   * - ``pa_OptimaPreSolveFirstIters``
     - 6000
     - Sets the iteration limit for each pass of the reduced first solve. The solver stops a pass that makes no progress.
   * - ``pa_OptimaPreSolveSeed``
     - 1 (on)
     - The first pass of the reduced first solve starts from the simple energy-minimizing estimate. If a pass needs more than 300 steps, the solver does not use the reduced first solve for that calculation.
   * - ``pa_OptimaEmptyPreSolveSkip``
     - 1 (on)
     - The reduced first solve can find no usable set of species. Then the new tries of that calculation do not use it.
   * - ``pa_OptimaColdLevel``
     - 1 (on)
     - If the system does not use the reduced first solve, a cold calculation starts from a simple energy-minimizing estimate. Two copies of one solid solution start at different compositions.
   * - ``pa_OptimaLevelStart``
     - 1 (on)
     - For systems with only solids and other mixed condensed phases, a cold calculation first finds which mixed phases form and their compositions. It then starts from that result.
   * - ``pa_OptimaCgSeed``
     - 1e-6 (on)
     - Gives a better start to a new cold try. It uses the phases that are likely to be stable.
   * - ``pa_OptimaEarlyStabilityAt``
     - 0 (auto)
     - Lets Optima find early that a phase must disappear. Without it, the phase becomes smaller slowly.
   * - ``pa_OptimaDcFloor``
     - 0 (auto)
     - Sets the smallest amount that Optima can represent for an absent species.
   * - ``pa_OptimaColdTieSeed``
     - 1e-6 (on)
     - In the cold start, two or more members of a phase can have the same price. Each such member then starts at most at this fraction of the phase amount. 0 = off.
   * - ``pa_OptimaEarlyCapWait``
     - 100 (on)
     - In a cold calculation, the early cap (``pa_OptimaEarlyStabilityAt``) does not stop a solve while its error still becomes smaller. It waits for at most this number of iterations. 0 = off.
   * - ``pa_OptimaStallReseed``
     - 1
     - Optima, cold start. When the first solve stalls, the solver tests the solid solutions for a better composition. A solid solution that holds almost nothing and lowers G at another composition gets material at that composition. Then the solve runs again. 0 = off.
   * - ``pa_OptimaTwinProbe``
     - 50
     - Optima, cold start. The system has no aqueous phase and two non-ideal solid solutions with the same end-members. The first solve stops at this step for the test of ``pa_OptimaStallReseed``. 0 = off. Use it only with ``pa_OptimaStallReseed`` on.
   * - ``pa_OptimaFloorFit``
     - 1e-16 (on)
     - An element can have less material than its species need at the floor amount. Then Optima lowers the floor to 1e-14, and from there by factors of 10 until every element fits. The floor does not go below this value. A floor that is already lower stays as it is. If an element still does not fit, a warning names the element.
   * - ``pa_OptimaNetDefer``
     - 1
     - Optima part of an AIA or SIA call in a system without an aqueous phase. The last solve after a stall runs only in a second try of the call. The second try runs only when the call fails. 0 = off.


Warm start (Optima)
-------------------

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - Setting
     - Default
     - What it does
   * - ``pa_OptimaWarmFloorPin``
     - 10 (on)
     - Optima, warm start. A species that fell since the last warm call starts exactly at the floor when its last amount was at most this many times its floor amount. A species with more keeps its last amount. 0 = off.
   * - ``pa_OptimaWarmFloorPinSteady``
     - 3 (on)
     - Optima, warm start after an earlier warm call. A species that did not fall since then starts at the floor only when its last amount was at most this many times its floor amount. A steady trace species keeps its amount better than one that is moved to the floor. A first warm call, and a falling species, use ``pa_OptimaWarmFloorPin``. A value equal to ``pa_OptimaWarmFloorPin`` treats all species the same.


Stop rules (Optima)
-------------------

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - Setting
     - Default
     - What it does
   * - ``pa_OptimaStallWindow``
     - 100 (on)
     - Stops a calculation that does not improve for this number of iterations. A new try can then start sooner.
   * - ``pa_OptimaStallWindowWarm``
     - 200 (on)
     - A warm calculation waits at least this number of iterations before ``pa_OptimaStallWindow`` stops it. A warm calculation starts near its result, so a slow part often ends in success. 0 = the same as a cold calculation.
   * - ``pa_OptimaStallNetFactor``
     - 5 (on)
     - After a stall, Optima solves one more time with the stall check off. The limit of this last solve is max(``pa_OptimaStallNetFloor``, ``pa_OptimaStallNetFactor`` × the iterations of the solve that stalled), but not more than the normal limit. 0 = the normal limit.
   * - ``pa_IpmTwinSplit``
     - 1e-6 (on)
     - After a warm GEMS3K IPM calculation, two copies of one solid solution can keep one composition where they should split into two phases. The solver then tests that composition. If a split is lower by more than this value (RT per mole), the calculation is solved again from a cold start. 0 = off.
   * - ``pa_OptimaFrozenCut``
     - 20 (on)
     - Stops a calculation when its energy and error do not change for this number of iterations. The finishing step and the new tries then take over.
   * - ``pa_OptimaTailStop``
     - 100 (on)
     - Stops a calculation when its energy does not change for this number of iterations and the error is only on trace amounts. The solver checks the phase stability at the stop point. If the check passes, the solver takes the point as the result.
   * - ``pa_OptimaTailStopWarm``
     - 10 (on)
     - The same as ``pa_OptimaTailStop``, for a warm calculation (SOP, SHP).
   * - ``pa_OptimaTailDryOnly``
     - 4 (on)
     - Sets where the tail stop acts. 4 = also in a cold calculation without pH, Eh or O2 targets, when the remaining error is only on members of nearly absent solid solutions. Optima then holds these phases and checks the result, also after a phase-selection solve.
   * - ``pa_OptimaSnapLeaving``
     - 2 (on)
     - In a warm restart, a species that goes to zero can limit the step many times in a row. After this number of steps, the solver puts the species on its floor.
   * - ``pa_OptimaCapNudges``
     - 3 (only with ``pa_OptimaCallCap``)
     - Sets how many times the solver repeats a calculation that reached its cap. Each repeat changes the amounts by a very small value.
   * - ``pa_OptimaStallNetFloor``
     - 1000
     - Optima. The smallest step limit of the last solve after a stall. ``pa_OptimaStallNetFactor`` sets the limit as a multiple of the stall step.
   * - ``pa_OptimaTailRepair``
     - 1 (on)
     - Optima modes. After the solver stops a slow end of the iterations, it can correct the mass balance of an answer that it accepts. With 1, this correction stays possible also in the solves that follow. 0 = only in the same solve.


Water (Optima)
--------------

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - Setting
     - Default
     - What it does
   * - ``pa_OptimaEmptySolvent``
     - 1 (on)
     - If the water in a cold calculation is at or below its minimum amount, the solver adds water. This is the case when the dissolved amounts are larger than the water.
   * - ``pa_OptimaDryRetry``
     - 0 (off)
     - A calculation can end with almost no liquid water, while the bulk can form much more. Then the solver solves again from a start that first puts hydrogen and oxygen into water.
   * - ``pa_OptimaDryTrapFloor``
     - 0.01 (on)
     - For concentrated brines (Pitzer or UNIQUAC water). A cold solve can stop with almost no water while the bulk can form much more. Then Optima solves again and keeps the water at or above this fraction of the largest water amount that the bulk can form. Then it lowers this floor as far as the water model allows, and solves one last time without the floor. 0 = off.
   * - ``pa_OptimaHydDissolve``
     - 1 (on)
     - The water phase can be absent but tend to form while hydrated solids are present. Then the smallest hydrate gives its water to the water phase, for one solve. A free solve follows. This occurs at most once in a calculation. 0 = off.
   * - ``pa_OptimaWaterCap``
     - 1 (on)
     - In phase selection, the dissolved species can be more than the water. Then Optima puts water back once in a calculation. In that solve, no solid can hold more than half of that water. A free solve follows. 0 = off.
   * - ``pa_OptimaWaterGuard``
     - 1 (on)
     - Concentrated brines. After the water ran out, the solver starts again from the last iteration before the water fell. In this calculation, a term with this weight keeps water in the system. Then the solver calculates once more without the term. 0 = off.
   * - ``pa_OptimaWaterGuardEarly``
     - 1 (on)
     - Concentrated brines. When one step removes most of the water, the solver stops this calculation as soon as the water is 100 times less than before. Then it starts the water guard at once. 0 = the solver waits for the check after 100 iterations.
   * - ``pa_OptimaDryTrapStall``
     - 1 (on)
     - Concentrated brines. In the new calculation after the water ran out, a stage that the stall check stopped is a failed stage. 0 = only the result of the stage counts.


Both solvers
------------

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - Setting
     - Default
     - What it does
   * - ``pa_TpdStrongBasins``
     - 4 (on)
     - The thorough check of whether a mixed phase can form tries each start composition one time.
   * - ``pa_LogBarrierTau``
     - 1e-16
     - A very small numerical push that keeps pure minerals away from exactly zero.
   * - ``pa_StabTPD``
     - 1 (on)
     - Reports, in the diagnostic trace only, that a mixed phase must be in the result when it is not.
   * - ``pa_FilloutBudget``
     - 0 (off)
     - Limits how much the start guess can change the element totals. The limit is a fraction of the amount of each element.
   * - ``pa_RescueWalkSteps``
     - 8
     - Sets the number of equal steps in the walk from the previous result to the new composition.
   * - ``pa_RescueBudget``
     - 100000 (on)
     - The rescue (``pa_FailRescue``) skips steps 1 to 4 after the call has used this number of iterations. The count includes the first attempt and both solvers. Step 5, the other solver, still runs one time. 0 = no limit.
   * - ``pa_NoWaterLogO2``
     - -20 (on)
     - For a system without an aqueous phase, where O2 is a gas species and no other species fixes the redox level. The solver fixes the O2 fugacity at 10^value bar. A GEMS3K IPM calculation of such a system uses the Optima path. 0 = off.
   * - ``pa_FixedAmountCheck``
     - 1 (on)
     - All modes. When the lower limits of the species need more of an element than the bulk composition contains, the call stops at once with an input error. 0 = off.


GEMS3K IPM solver
-----------------

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - Setting
     - Default
     - What it does
   * - ``pa_ColdRetryNudges``
     - 4 (on)
     - If a cold calculation (AIA) fails, the solver tries again up to this number of times. Each try uses a composition that is changed by a very small value. The solver then finishes at the exact composition.
   * - ``pa_IpmStallWindow``
     - 30 (on)
     - Stops when the energy and the composition do not change for this number of iterations.
   * - ``pa_IpmNoProgress``
     - 500 (on)
     - Needs a build with Optima. The solver stops if the energy does not improve for this number of iterations.
   * - ``pa_IpmNoProgressNoSS``
     - 100 (on)
     - The same as ``pa_IpmNoProgress``, while no solid solution is present. When a solid solution is present, ``pa_IpmNoProgress`` applies. 0 = always ``pa_IpmNoProgress``.
   * - ``pa_IpmAugmentedKKT``
     - 2
     - Sets how the solver solves the equations of each step.
   * - ``pa_IpmKktCond``
     - 3e9 (on)
     - With ``pa_IpmAugmentedKKT`` > 0, the solver first makes the small system of equations of each step. If its condition estimate is below this value, the solver uses that solution. Otherwise it uses the augmented solve. 0 = always the augmented solve.
   * - ``pa_IpmFullStep``
     - 1e-4 (on)
     - Near the solution, the GEMS3K IPM solver takes the full step and does not search for the step length. The solver does this when its convergence criterion is below this value. If an amount limits the step, the solver searches for the step length as usual. 0 = off.
   * - ``pa_IpmLevelStart``
     - 2 (on)
     - A cold calculation (AIA) on a system without aqueous, gas or sorption phases starts from the leveled solution. This is a linear calculation with the mixed phases at their best compositions.
   * - ``pa_IpmQrSortPivot``
     - 100 (on)
     - A step with at least this number of active species uses a faster and more accurate method for its equations.
   * - ``pa_IpmQrGivens``
     - 20 (on)
     - With ``pa_IpmQrSortPivot``, a large step of a system with at least this number of elements is solved row by row. This method skips the zero values and is faster. 0 = off.
   * - ``pa_MbReproject``
     - 1 (on)
     - A final correction that makes the element totals agree exactly.
   * - ``pa_PSTALL``
     - 1 (on)
     - Lets the mass-balance step stop early when it does not improve.
   * - ``pa_MbClassRule``
     - 0 (off)
     - Checks the totals of major elements in absolute terms and the totals of trace elements in relative terms. The value is the ratio of trace to major.
   * - ``pa_NativeOptimaFinish``
     - 500 (on)
     - Needs a build with Optima. A solid can be left out, or be in a trace amount, and still tend to form. Then Optima finishes the result. The solver keeps the new result only if it is better. Optima also finishes a calculation that reaches its iteration limit or fails to solve its equations, from the point where it stopped. The activity of a dissolved species can differ from its molality times its activity coefficient by more than 0.01 in log10. Then Optima also finishes the result. If only species that depend on an undetermined redox level disagree, there is no finish, only a warning.

   * - ``pa_PhaseSmoothing``
     - 1 (on)
     - The GEMS3K IPM solver damps the change of the non-ideal corrections of a solid or melt solution between iterations by 1/(1 + sum of x·\|ln γ\|). It damps a species only when its correction changes direction; a steady change is not damped. The aqueous, sorption and polyelectrolyte phases keep the ``pa_AG`` / ``pa_DGC`` rule. 0 = the ``pa_AG`` / ``pa_DGC`` rule for every phase.
   * - ``pa_IpmBalanceStep``
     - 3
     - After a step, the GEMS3K IPM solver can add a small correction that restores the mass balance. 2 = the correction is solved on its own, with each element scaled to the same size; a species below 1e-10 of its phase gets no correction, except when only such species hold an element. A pure phase, or a phase that holds below 1e-10 of each of its elements, gets no correction while the step makes it smaller. If nothing in the system fixes the redox state and each element has one valence in all species (no H2 or O2), the hydrogen balance follows from the oxygen and charge balances. 3 = as 2, but only after a step that leaves the balance outside its tolerance (default). 1 = the correction uses the equations of the step. 0 = off.
   * - ``pa_PsscCleanupBudget``
     - 3
     - Phase selection can raise a species of a present mixed phase that was set to zero. 3 = as 2, and a present pure phase that stays oversaturated and is limited by a trace element gets that element from its dissolved species, up to saturation. 2 = all raises of one pass together use at most the amount of each element that the system has, and a species is not raised when its estimated mole fraction is above 1. 1 = each raise can use the full amount of each element. 0 = a fixed raise.
   * - ``pa_DcMinMolecule``
     - 0 (off)
     - On a cold start (AIA), the GEMS3K IPM solver removes a species only when it is less than one molecule in real moles. Without this setting, the limit is ``pa_DcMin``. Use it together with ``pa_IpmBalanceStep``. 0 = off.
   * - ``pa_IpmJumpAhead``
     - 0 (off)
     - Two successive steps of the GEMS3K IPM solver can point in the same direction and become shorter at a steady ratio. Then the solver tries a longer step in that direction. It keeps the longer step only if the energy becomes lower and the mass balance does not become worse. 1 = on.
   * - ``pa_TracePolish``
     - 1e-5 (on)
     - After the GEMS3K IPM solver stops, the solver calculates each trace element again. A trace element has less than this fraction of the total amount in the system. The potentials of all other elements stay fixed. A pure solid of the element can limit its potential at saturation. The solver keeps the result only if the energy does not increase. The mass balance must also stay within its tolerance, or not become worse than before. A dissolved species that the input switches off stays at zero. Each phase must stay dilute in the trace species. 0 = off.
   * - ``pa_IpmWarmAbsent``
     - 2 (on)
     - After a warm GEMS3K IPM calculation, the solver checks each absent solid solution with its exact stability index. If a phase should form, the calculation starts again cold. A phase that the input holds at zero is not checked. 0 = off. With 2, a phase with two or three members is first scanned on a grid of compositions, including the edges of the grid. After a change of temperature or pressure, an index above 1e-5 is enough. This finds a melt that forms just past a phase boundary. With 2, a repeat from the ordinary start after a failed calculation keeps its result only if no absent solid solution must form.
   * - ``pa_SatTest``
     - 1e-4 (on)
     - Phase selection can add a solid phase in a calculation that then becomes undersaturated by more than this value (log10). Then the GEMS3K IPM solver removes it again, once in a calculation. It comes back only when it is oversaturated by more than ``pa_DF``. 0 = off.
   * - ``pa_IpmTwinLabel``
     - 1 (on)
     - After a GEMS3K IPM calculation, a solid solution held by one of two identical copies goes into the copy whose major end-members fit its composition best. This is the same as ``pa_OptimaTwinLabel`` = 2. G does not change. 0 = off.
   * - ``pa_NativeFinishTarget``
     - 1 (on)
     - Needs a build with Optima. The Optima finish (``pa_NativeOptimaFinish``) also runs when a pH or Eh target is set. The GEMS3K IPM solver does not use the target, so the finish runs without it. 0 = off.
   * - ``pa_IpmBrineDryStart``
     - 0.01 (on)
     - For brine water (Pitzer, EUNIQUAC or ELVIS) only. A start with less water than this fraction of the largest water amount that the bulk can form gets that amount of water. 0 = off.
   * - ``pa_AqActivityPrimal``
     - 1 (on)
     - GEMS3K IPM solver. Sometimes the activities from the solver do not agree with molality times activity coefficient. Then the activities and the pH come from the amounts. 0 = off.
   * - ``pa_IpmMolalEnergy``
     - 1 (on)
     - GEMS3K IPM solver. For an aqueous phase on the molality scale (Pitzer, SIT), the step-length search uses the Gibbs energy of that scale. The convergence test is then 10 times tighter. 0 = off.
   * - ``pa_IpmTraceSolidStop``
     - 1e-5 (on)
     - GEMS3K IPM solver. The solve stops only when every present pure solid that tends to grow has log10 SI below this value. The amount of the solid does not matter. 0 = off.
   * - ``pa_IpmTraceSolidWeight``
     - 1e-5 (on)
     - GEMS3K IPM solver, warm start. A pure solid in a trace amount that still tends to grow gets the weight of this fraction of the system. Then the solver brings it to saturation. The setting does not apply to solutions and solid solutions. 0 = off.
   * - ``pa_IpmWarmMbrOptima``
     - 1 (on)
     - GEMS3K IPM solver, warm start. When the mass balance refinement fails after a phase change, Optima continues from that state. A cold start follows only if Optima also fails. 0 = off.
   * - ``pa_IpmWaterLost``
     - 1 (on)
     - GEMS3K IPM solver, phase check. The aqueous phase can lose its water at a wrong answer. If liquid water would form, the phase check puts the aqueous phase back. 0 = off.
   * - ``pa_NativeRescueCap``
     - 2000
     - GEMS3K IPM solver. When it stops without progress, the first Optima attempt gets this step limit. The limit is never below ``pa_NativeOptimaFinish``. 0 = ``pa_NativeOptimaFinish``.
   * - ``pa_PsscLimitBounds``
     - 2 (on)
     - GEMS3K IPM solver. The phase check also tests a phase with amount limits, if its species can be above zero. A lower limit above zero makes an absent phase form. Inserted amounts stay within the limits. 0 = off. With 2, in a system of pure phases only, the automatic start also keeps each species within its limits, also an upper limit of 0 or a very small one.
   * - ``pa_WarmFloorSeed``
     - 2 (on)
     - GEMS3K IPM solver, warm start after an Optima result. Optima gives 0 to some absent species. The warm start gives these species their floor amount again. 2 = a pure phase far from saturation (stability index -1 or lower) starts at 0. 1 = all these species get their floor amount. 0 = no species gets it.
   * - ``pa_IpmColdAbsent``
     - 1 (on)
     - After a cold GEMS3K IPM calculation (AIA) that ends OK, the solver checks each absent solid solution with its exact stability index. If a phase should form, Optima tries the answer once with that phase. The solver keeps the result with the lower G. This check uses the step of ``pa_OptimaTpdReseed``. It does not depend on the values of ``pa_OptimaTpdReseed`` and ``pa_IpmWarmAbsent``. 0 = off.
   * - ``pa_PhaseSmoothingMin``
     - 1e-7
     - The GEMS3K IPM solver smooths a change of a chemical potential term only when the change is at least this value. This limit is for the solid and melt solutions. A solid solution can swing between iterations by small changes. A smaller limit smooths these changes too.
   * - ``pa_AqSmoothingMin``
     - 1e-5
     - The same limit for the aqueous, sorption and polyelectrolyte phases.
   * - ``pa_PhaseSmoothingNear``
     - 1e-4
     - ``pa_PhaseSmoothingMin`` acts only when the convergence criterion is below this value. Before that, the solver uses the limit of ``pa_AqSmoothingMin``. 0 = ``pa_PhaseSmoothingMin`` acts always.
   * - ``pa_PhaseSmoothingFlips``
     - 3
     - ``pa_PhaseSmoothingMin`` acts on a species only after the change of its term changed sign this number of times in a row. A change in one direction is not smoothed. 0 = no such condition.


Hybrid modes (HOP, SHP)
-----------------------

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - Setting
     - Default
     - What it does
   * - ``pa_HopAcceptRepair``
     - 1 (on)
     - HOP and SHP. The Optima part can correct a small element-balance error before its acceptance test. 0 = off.
   * - ``pa_HopLegCap``
     - 1500 (on)
     - HOP and SHP without a pH or Eh target. The Optima part stops after this number of steps. If its point passed the acceptance test and has a lower G, HOP keeps it. If not, the GEMS3K IPM result is reported as OK. The same applies when the Optima part stops without a result or ends at a higher G. 0 = off.
   * - ``pa_HopNoProgTargets``
     - 1 (on)
     - HOP and SHP. The no-progress stop (``pa_IpmNoProgress``) of the GEMS3K IPM part also works with a pH or Eh target. 0 = off.
   * - ``pa_HopPHAgree``
     - 0.05 (on)
     - HOP and SHP. An Optima result with an extreme pH is kept when the GEMS3K IPM result has a pH within this value. 0 = off.


Activity models
---------------

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - Setting
     - Default
     - What it does
   * - ``pa_SystemWaterMass``
     - 1 (on)
     - Aqueous models. The activity models use the molar mass of water from the system data, as the molalities do. 0 = the constant 18.01528 g/mol, as in versions before 5.4.
   * - ``pa_DaviesWaterActivity``
     - 1 (on)
     - Davies aqueous model. The activity of water uses the term that agrees with the activity coefficients of the ions (Gibbs-Duhem). 0 = the term of versions before 5.4.
   * - ``pa_SitMolalScale``
     - 1 (on)
     - SIT aqueous model. The activities of the dissolved species are on the molality scale, as in the NEA TDB guidelines and in the Pitzer model. 0 = the asymmetric convention of the other aqueous models, as in versions before 5.4.
   * - ``pa_SitNeutralSelf``
     - 1 (on)
     - SIT aqueous model. A coefficient of a neutral species with itself is used, as in the Pitzer model. 0 = it is not used.
   * - ``pa_SitWaterActivity``
     - 1 (on)
     - SIT aqueous model. The activity of water comes from the SIT osmotic coefficient, as in the NEA TDB guidelines. 0 = ideal water (mole fraction), as in versions before 5.4.


Names with no effect
--------------------

xGEMS accepts these names in project files, so old files load unchanged. They have no effect:
``pa_LpDualFillout``, ``pa_OptimaLSWindow``, ``pa_IpmLoopTweaks``, ``pa_OptimaFDDiagFloor``,
``pa_MbPivotSplit``, ``pa_OptimaPhaseCompaction``, ``pa_OptimaReadmitSeed``, ``pa_MbTrendPhaseDecay``,
``pa_OptimaMaxStepRatio``, ``pa_GAR``, ``pa_GAH``.
