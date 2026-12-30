classdef Block_Crossover < BLOCK
% Unified crossover for real variables
% nParents --- 2 --- Number of parents generating one offspring
% nSets    --- 5 --- Number of parameter sets

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    properties(SetAccess = private)
        nParents;	% <hyperparameter> Number of parents for generating an offspring
        nSets;      % <hyperparameter> Number of weight sets
        Weight;     % <parameter> Weight sets
        Fit;        % <parameter> Probability of using each weight set
    end
    methods
        %% Default settings of the block
        function obj = Block_Crossover(nParents,nSets)
            obj.nParents = nParents;	% Hyperparameter
            obj.nSets    = nSets;     	% Hyperparameter
            obj.lower    = repmat([0 -1 1e-20],1,(nParents-1)*nSets);	% Lower bounds of parameters
            obj.upper    = ones(1,3*(nParents-1)*nSets);              	% Upper bounds of parameters
            % Randomly set the parameters
            obj.parameter = unifrnd(obj.lower,obj.upper);
            obj.ParameterAssign();
        end
        %% Assign parameters to variables
        function ParameterAssign(obj)
            obj.Weight = reshape(obj.parameter,[],obj.nSets)';
            obj.Fit    = cumsum(obj.Weight(:,3:3:end),1);
            obj.Fit    = obj.Fit./repmat(max(obj.Fit,[],1),size(obj.Fit,1),1);
        end
        %% Main procedure of the block
        function Main(obj,Problem,Precursors,Ratio)
            ParentDec  = obj.Gather(Problem,Precursors,Ratio,2,obj.nParents);
            [N,D]      = size(ParentDec);
            ParentDec  = reshape(ParentDec,obj.nParents,N./obj.nParents,D);
            weight1    = reshape(obj.Weight(:,1:2:end),[],1);
            weight2    = reshape(obj.Weight(:,2:2:end),[],1);
            type       = reshape(sum(rand((N-N./obj.nParents)*D,1)>repmat(obj.Fit,1,N./obj.nParents*D)',2)+1+repmat((0:obj.nParents-2)'*obj.nSets,N./obj.nParents*D,1),[],D);
            R          = reshape(repmat(randn(N-N./obj.nParents,1),1,D).*weight1(type)+weight2(type),obj.nParents-1,N./obj.nParents,D);
            R          = cat(1,1-sum(R,1),R);
            OffDec     = reshape(sum(ParentDec.*R,1),[],D);
            obj.output = min(repmat(Problem.upper,size(OffDec,1),1),max(repmat(Problem.lower,size(OffDec,1),1),OffDec));
        end
    end
end