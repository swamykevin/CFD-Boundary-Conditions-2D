function history = build_history(momentumX,momentumY,continuity,nIterations)
%BUILD_HISTORY Trim and package residual histories.

history.iteration = (1:nIterations).';
history.momentumX = momentumX(1:nIterations);
history.momentumY = momentumY(1:nIterations);
history.continuity = continuity(1:nIterations);
end
