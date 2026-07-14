classdef PolynomialChaos
%POLYNOMIALCHAOS Polynomial-chaos operations used by the flow solvers.
%   The public methods are:
%     rules = quadratureRules(family, maximumOrder)
%       Input:  polynomial family ('Hermite' or 'Legendre') and the largest
%               one-dimensional quadrature order to construct.
%       Output: struct array of rules; each entry has node field Xi and
%               weight field w.
%
%     coefficients = polynomialCoefficients(normalizeBasis, order, family)
%       Input:  normalization flag, one-dimensional order, and family.
%       Output: polynomial coefficient row in descending powers.
%
%     degrees = multiIndex(index, dimension)
%       Input:  zero-based basis index and stochastic dimension.
%       Output: corresponding total-degree multi-index row.
%
%     [nodes, weights] = sparseGrid(dimension, level, rules)
%       Input:  stochastic dimension, sparse-grid level, and one-dimensional
%               quadrature rules (one shared rule or one per dimension).
%       Output: multidimensional sparse-grid nodes and weights.
%
%     moment = basisProduct(normalizeBasis, indices, dimension, family)
%       Input:  normalization flag, zero-based basis indices, stochastic
%               dimension, and polynomial family.
%       Output: scalar expectation of the product of the requested basis
%               polynomials.
%
%     coefficients = lognormalCoefficients(gaussianModes, meanValue, ...
%             coefficientOfVariation, dimension, expansionOrder)
%       Input:  KL Gaussian modes, field mean, coefficient of variation,
%               stochastic dimension, and total polynomial order.
%       Output: spatial-point by basis-term matrix of lognormal PCE
%               coefficients.
%
%   Private methods implement the quadrature rules and polynomial recurrences:
%     gaussHermiteRules(maximumOrder) -> Hermite rule struct array.
%     gaussLegendreRules(maximumOrder) -> Legendre rule struct array.
%     hermitePolynomial(order) -> unnormalized Hermite coefficient row.
%     legendrePolynomial(order) -> unnormalized Legendre coefficient row.
%     quadratureLegendrePolynomial(order) -> quadrature-normalized row.

methods (Static)
    function rules = quadratureRules(family, maximumOrder)
        %QUADRATURERULES Build one-dimensional rules through maximumOrder.
        switch family
            case 'Hermite'
                rules = PolynomialChaos.gaussHermiteRules(maximumOrder);
            case 'Legendre'
                rules = PolynomialChaos.gaussLegendreRules(maximumOrder);
            otherwise
                error('Unsupported polynomial family: %s', family);
        end
    end

    function coefficients = polynomialCoefficients(normalizeBasis, order, family)
        %POLYNOMIALCOEFFICIENTS Return one-dimensional gPC coefficients.
        switch family
            case 'Hermite'
                coefficients = PolynomialChaos.hermitePolynomial(order);
                if normalizeBasis
                    coefficients = (1/sqrt(factorial(order)))*coefficients;
                end
            case 'Legendre'
                coefficients = PolynomialChaos.legendrePolynomial(order);
                if normalizeBasis
                    coefficients = sqrt(2)*sqrt((2*order + 1)/2)*coefficients;
                end
            otherwise
                error('Unsupported polynomial family: %s', family);
        end
    end

    function degrees = multiIndex(index, dimension)
        %MULTIINDEX Map a zero-based basis index to total-degree ordering.
        previousBlockEnd = 0;
        blockEnd = 1;
        totalDegree = 0;
        while index >= blockEnd
            previousBlockEnd = blockEnd;
            blockEnd = blockEnd + factorial((totalDegree + 1) + dimension - 1)/ ...
                factorial(totalDegree + 1)/factorial(dimension - 1);
            totalDegree = totalDegree + 1;
        end

        blockEnd = previousBlockEnd + 1;
        recursiveOffset = 0;
        degrees = zeros(1, dimension);
        for firstDegreeOffset = 0:totalDegree
            if index < blockEnd
                degrees(1) = totalDegree - firstDegreeOffset;
                if dimension ~= 1
                    for lowerDegree = 0:firstDegreeOffset - 1
                        recursiveOffset = recursiveOffset + ...
                            factorial(lowerDegree + dimension - 2)/ ...
                            factorial(lowerDegree)/factorial(dimension - 2);
                        degrees(2:end) = PolynomialChaos.multiIndex( ...
                            recursiveOffset + index - previousBlockEnd, dimension - 1);
                    end
                end
                break
            else
                previousBlockEnd = blockEnd;
                blockEnd = blockEnd + factorial(firstDegreeOffset + 1 + dimension - 2)/ ...
                    factorial(firstDegreeOffset + 1)/factorial(dimension - 2);
            end
        end
    end

    function [nodes, weights] = sparseGrid(dimension, level, varargin)
        %SPARSEGRID Construct a Smolyak sparse quadrature grid.
        multiIndices = [];
        for index = 1:level^dimension
            candidate = ones(1, dimension);
            for coordinate = 1:dimension
                candidate(coordinate) = ...
                    mod(floor(index/level^(dimension-coordinate)), level) + 1;
                if sum(candidate) > level + dimension - 1
                    break
                end
            end
            if sum(candidate) >= level && ...
                    sum(candidate) <= level + dimension - 1
                multiIndices = [multiIndices; candidate]; %#ok<AGROW>
            end
        end

        nodes = [];
        weights = [];
        for grid = 1:size(multiIndices,1)
            numberOfPoints = prod(multiIndices(grid,:));
            gridNodes = zeros(numberOfPoints, dimension);
            gridWeights = ones(numberOfPoints, 1);

            for coordinate = 1:dimension
                if coordinate < dimension
                    repetitions = prod(multiIndices(grid,coordinate+1:end));
                else
                    repetitions = 1;
                end
                numberOfBlocks = numberOfPoints/ ...
                    repetitions/multiIndices(grid,coordinate);
                for block = 1:numberOfBlocks
                    for point = 1:multiIndices(grid,coordinate)
                        first = (block-1)*repetitions*multiIndices(grid,coordinate) + ...
                            (point-1)*repetitions + 1;
                        last = (block-1)*repetitions*multiIndices(grid,coordinate) + ...
                            point*repetitions;
                        if numel(varargin) == 1
                            rule = varargin{1};
                        else
                            rule = varargin{coordinate};
                        end
                        gridNodes(first:last,coordinate) = ...
                            rule(multiIndices(grid,coordinate)).Xi(point)* ...
                            ones(repetitions,1);
                        gridWeights(first:last) = gridWeights(first:last)* ...
                            rule(multiIndices(grid,coordinate)).w(point);
                    end
                end
            end

            coefficient = (-1)^(level + dimension - ...
                sum(multiIndices(grid,:)) - 1)* ...
                nchoosek(dimension - 1, sum(multiIndices(grid,:)) - level);
            gridWeights = gridWeights*coefficient;

            nodes = [nodes; gridNodes]; %#ok<AGROW>
            weights = [weights; gridWeights]; %#ok<AGROW>
            [nodes, order] = sortrows(nodes);
            weights = weights(order);

            for point = 1:size(gridNodes,1)
                appendedIndex = size(nodes,1) - size(gridNodes,1) + point;
                sortedIndex = find(order == appendedIndex);
                if sortedIndex ~= 1 && ...
                        isequal(nodes(sortedIndex,:), nodes(sortedIndex-1,:))
                    weights(sortedIndex-1) = weights(sortedIndex-1) + weights(sortedIndex);
                    weights(sortedIndex) = 0;
                end
                if sortedIndex ~= size(nodes,1) && ...
                        isequal(nodes(sortedIndex,:), nodes(sortedIndex+1,:))
                    weights(sortedIndex) = weights(sortedIndex) + weights(sortedIndex+1);
                    weights(sortedIndex+1) = 0;
                end
            end

            keep = find(weights);
            nodes = nodes(keep,:);
            weights = weights(keep);
        end
    end

    function moment = basisProduct(normalizeBasis, indices, dimension, family)
        %BASISPRODUCT Expected product of multidimensional gPC polynomials.
        multiIndices = zeros(length(indices), dimension);
        for polynomial = 1:length(indices)
            multiIndices(polynomial,:) = ...
                PolynomialChaos.multiIndex(indices(polynomial), dimension);
        end

        maximumDegree = max(sum(multiIndices, 1));
        moments = zeros(max(2, maximumDegree) + 1, 1);
        switch family
            case 'Hermite'
                % Moments of a standard Gaussian random variable.
                moments(1) = 1;
                moments(2) = 0;
                moments(3) = 1;
                for degree = 4:length(moments)
                    moments(degree) = (degree - 2)*moments(degree - 2);
                end
            case 'Legendre'
                % Moments of a uniform random variable on [-1,1].
                moments(1) = 1;
                for degree = 2:length(moments)
                    if mod(degree - 1, 2) == 0
                        moments(degree) = 1/degree;
                    else
                        moments(degree) = 0;
                    end
                end
            otherwise
                error('Unsupported polynomial family: %s', family);
        end

        moment = 1;
        for stochasticVariable = 1:dimension
            productPolynomial = 1;
            for polynomial = 1:length(indices)
                coefficients = PolynomialChaos.polynomialCoefficients( ...
                    normalizeBasis, multiIndices(polynomial,stochasticVariable), family);
                productPolynomial = conv(productPolynomial, coefficients);
            end
            moment = moment*(moments(length(productPolynomial):-1:1)'*productPolynomial');

            % Remove only the same roundoff-sized entries discarded by the
            % previous tensor-assembly routine.
            if abs(moment) > 0 && ...
                    abs(moment) < 10*eps*(length(indices)*dimension)^3
                moment = 0;
            end
        end
    end

    function coefficients = lognormalCoefficients(gaussianModes, meanValue, ...
            coefficientOfVariation, dimension, expansionOrder)
        %LOGNORMALCOEFFICIENTS Expand a lognormal field in normalized Hermite polynomials.
        gaussianMean = log(meanValue) + ...
            log(1/sqrt(coefficientOfVariation^2 + 1));
        gaussianStandardDeviation = ...
            sqrt(log(coefficientOfVariation^2 + 1));

        quadrature = PolynomialChaos.quadratureRules( ...
            'Hermite', 2*expansionOrder + 1);

        numberOfPolynomials = 0;
        for degree = 0:expansionOrder
            numberOfPolynomials = numberOfPolynomials + ...
                factorial(degree + dimension - 1)/factorial(degree)/factorial(dimension - 1);
        end

        basisNorms = zeros(numberOfPolynomials, 1);
        for polynomial = 1:numberOfPolynomials
            basisNorms(polynomial) = PolynomialChaos.basisProduct( ...
                true, [0 polynomial - 1 polynomial - 1], dimension, 'Hermite');
        end

        fprintf('\nComputing the lognormal polynomial-chaos coefficients ...')
        coefficients = ones(size(gaussianModes,1), numberOfPolynomials);
        coefficients(:,1) = coefficients(:,1)* ...
            exp(gaussianMean + 0.5*gaussianStandardDeviation^2);

        quadratureOrder = 2*expansionOrder + 1;
        for spatialPoint = 1:size(gaussianModes,1)
            coefficients(spatialPoint,2:numberOfPolynomials) = ...
                coefficients(spatialPoint,2:numberOfPolynomials)* ...
                exp(gaussianMean + 0.5*sum(( ...
                gaussianStandardDeviation*gaussianModes(spatialPoint,:)).^2));

            for polynomial = 2:numberOfPolynomials
                coefficients(spatialPoint,polynomial) = ...
                    coefficients(spatialPoint,polynomial)/basisNorms(polynomial);
                degrees = PolynomialChaos.multiIndex(polynomial - 1, dimension);

                for stochasticVariable = 1:dimension
                    shiftedMean = 0;
                    hermitePolynomial = PolynomialChaos.polynomialCoefficients( ...
                        true, degrees(stochasticVariable), 'Hermite');
                    for point = 1:quadratureOrder
                        shiftedMean = shiftedMean + quadrature(quadratureOrder).w(point)* ...
                            polyval(hermitePolynomial, ...
                            quadrature(quadratureOrder).Xi(point) + ...
                            gaussianStandardDeviation* ...
                            gaussianModes(spatialPoint,stochasticVariable));
                    end
                    coefficients(spatialPoint,polynomial) = ...
                        coefficients(spatialPoint,polynomial)*shiftedMean;
                end
            end
        end
        fprintf(' done.\n')
    end
end

methods (Static, Access = private)
    function rules = gaussHermiteRules(maximumOrder)
        for order = 1:maximumOrder
            conventionScale = ones(1, order + 1);
            for coefficient = 1:order + 1
                conventionScale(coefficient) = sqrt(2)^(order + 1 - coefficient);
            end

            nodes = sort(roots(PolynomialChaos.polynomialCoefficients( ...
                true, order, 'Hermite').*conventionScale));
            weights = zeros(1, order);
            for point = 1:order
                previousPolynomial = PolynomialChaos.polynomialCoefficients( ...
                    true, order - 1, 'Hermite');
                weights(point) = 2^(order - 1)*factorial(order)*sqrt(pi)/order^2/ ...
                    (sqrt(factorial(order - 1))*2^((order - 1)/2)* ...
                    polyval(previousPolynomial, nodes(point)*sqrt(2)))^2;
            end
            rules(order) = struct('Xi', sqrt(2)*nodes, 'w', weights/sqrt(pi)); %#ok<AGROW>
        end
    end

    function rules = gaussLegendreRules(maximumOrder)
        for order = 1:maximumOrder
            nodes = sort(roots(PolynomialChaos.quadratureLegendrePolynomial(order)));
            weights = zeros(1, order);
            for point = 1:order
                nextPolynomial = PolynomialChaos.quadratureLegendrePolynomial(order + 1);
                nextNormalization = sqrt((2*(order + 1) + 1)/2);
                weights(point) = 1/2*2*(1 - nodes(point)^2)/ ...
                    ((order + 1)^2*polyval( ...
                    nextPolynomial/nextNormalization, nodes(point))^2);
            end
            rules(order) = struct('Xi', nodes, 'w', weights); %#ok<AGROW>
        end
    end

    function coefficients = hermitePolynomial(order)
        switch order
            case 0
                coefficients = 1;
            case 1
                coefficients = [1 0];
            otherwise
                polynomialN = [1 0];
                polynomialNMinusOne = 1;
                for degree = 2:order
                    coefficients = conv([1 0], polynomialN) - ...
                        (degree - 1)*[zeros(1,2) polynomialNMinusOne];
                    if degree ~= order
                        polynomialNMinusOne = polynomialN;
                        polynomialN = coefficients;
                    end
                end
        end
    end

    function coefficients = legendrePolynomial(order)
        switch order
            case 0
                coefficients = 1;
            case 1
                coefficients = [1 0];
            otherwise
                polynomialN = [1 0];
                polynomialNMinusOne = 1;
                for degree = 2:order
                    coefficients = ((2*degree - 1)/degree)* ...
                        conv([1 0], polynomialN) - ((degree - 1)/degree)* ...
                        [zeros(1,2) polynomialNMinusOne];
                    if degree ~= order
                        polynomialNMinusOne = polynomialN;
                        polynomialN = coefficients;
                    end
                end
        end
    end

    function coefficients = quadratureLegendrePolynomial(order)
        coefficients = sqrt((2*order + 1)/2)* ...
            PolynomialChaos.legendrePolynomial(order);
    end

end
end
