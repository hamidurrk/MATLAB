clear
clc
close all

T = readtable('nordic_frequency.csv');
y = T{:,1};
y = y(:);

train = y(1:216);
test = y(217:240);

xTrain = (1:length(train))';
xTest = (217:240)';

disp(['Training length: ', num2str(length(train))])
disp(['Test length: ', num2str(length(test))])

figure
plot(xTrain, train, 'LineWidth', 1.5)
title('Training Series')
xlabel('t')
ylabel('Frequency deviation (mHz)')
grid on

p = polyfit(xTrain, train, 1);
trendSlope = p(1);
seasonalCorr = corr(train(1:end-24), train(25:end));
noiseStd = std(train);

disp(' ')
disp('Part (a)')
disp(['Estimated linear trend slope: ', num2str(trendSlope)])
disp(['Autocorrelation at lag 24: ', num2str(seasonalCorr)])
disp(['Standard deviation: ', num2str(noiseStd)])

if abs(trendSlope) < 0.01
    disp('No strong overall linear trend is visible.')
else
    disp('A noticeable trend is present.')
end

if abs(seasonalCorr) > 0.3
    disp('There is clear seasonality around period 24.')
else
    disp('Seasonality at period 24 is weak.')
end

disp('Because trend and/or seasonal structure may be present, the raw series should not be assumed stationary without testing.')

disp(' ')
disp('Part (b)')

[hRaw,pRaw,statRaw] = adftest(train);
disp('ADF test for raw training series')
disp(['Test statistic: ', num2str(statRaw)])
disp(['p-value: ', num2str(pRaw)])
if hRaw == 1
    disp('Conclusion: stationary at 5% level')
else
    disp('Conclusion: non-stationary at 5% level')
end

d = 0;
D = 0;
stationarySeries = train;
transformName = 'raw training series';

if hRaw == 0
    diff1 = diff(train);
    [hDiff1,pDiff1,statDiff1] = adftest(diff1);
    disp(' ')
    disp('ADF test for first difference')
    disp(['Test statistic: ', num2str(statDiff1)])
    disp(['p-value: ', num2str(pDiff1)])
    if hDiff1 == 1
        disp('Conclusion: stationary at 5% level')
        d = 1;
        stationarySeries = diff1;
        transformName = 'first-differenced series';
    else
        disp('Conclusion: non-stationary at 5% level')
        seasDiff = train(25:end) - train(1:end-24);
        [hSeas,pSeas,statSeas] = adftest(seasDiff);
        disp(' ')
        disp('ADF test for seasonal difference (lag 24)')
        disp(['Test statistic: ', num2str(statSeas)])
        disp(['p-value: ', num2str(pSeas)])
        if hSeas == 1
            disp('Conclusion: stationary at 5% level')
            D = 1;
            stationarySeries = seasDiff;
            transformName = 'seasonally differenced series';
        else
            disp('Conclusion: non-stationary at 5% level')
            both = diff(seasDiff);
            [hBoth,pBoth,statBoth] = adftest(both);
            disp(' ')
            disp('ADF test for first + seasonal difference')
            disp(['Test statistic: ', num2str(statBoth)])
            disp(['p-value: ', num2str(pBoth)])
            if hBoth == 1
                disp('Conclusion: stationary at 5% level')
            else
                disp('Conclusion: still non-stationary at 5% level')
            end
            d = 1;
            D = 1;
            stationarySeries = both;
            transformName = 'first- and seasonally-differenced series';
        end
    end
end

disp(' ')
disp(['Selected differencing: d = ', num2str(d), ', D = ', num2str(D)])
disp(['Stationary series used: ', transformName])

figure
plot((1:length(stationarySeries))', stationarySeries, 'LineWidth', 1.5)
title(['Stationary Transformed Series: ', transformName])
xlabel('t')
ylabel('Value')
grid on

disp(' ')
disp('Part (c)')

maxLag = 48;
conf = 1.96 / sqrt(length(stationarySeries));

figure
autocorr(stationarySeries, NumLags=maxLag)
title('ACF of Stationary Series')

figure
parcorr(stationarySeries, NumLags=maxLag)
title('PACF of Stationary Series')

disp(['95% confidence band: +/-', num2str(conf)])

disp(' ')
disp('Part (d)')
disp('Candidate model: SARIMA(0,1,0)(1,0,1)24')

model = arima('D',1,'Seasonality',24,'SARLags',1,'SMALags',1);
fitModel = estimate(model, train, 'Display', 'off');

[forecastVals, forecastMSE] = forecast(fitModel, 24, 'Y0', train);
lower95 = forecastVals - 1.96 * sqrt(forecastMSE);
upper95 = forecastVals + 1.96 * sqrt(forecastMSE);

rmse = sqrt(mean((forecastVals - test).^2));
mae = mean(abs(forecastVals - test));

disp(['RMSE: ', num2str(rmse)])
disp(['MAE: ', num2str(mae)])

figure
plot(xTrain, train, 'LineWidth', 1.2)
hold on
plot(xTest, test, 'LineWidth', 1.8)
plot(xTest, forecastVals, 'LineWidth', 1.8)
plot(xTest, lower95, '--', 'LineWidth', 1)
plot(xTest, upper95, '--', 'LineWidth', 1)
legend('Training','Test','Forecast','Lower 95%','Upper 95%','Location','best')
title('SARIMA Forecast vs Test Set')
xlabel('t')
ylabel('Frequency deviation (mHz)')
grid on
hold off

ResultTable = table(xTest, test, forecastVals, lower95, upper95, ...
    'VariableNames', {'t','TestObservation','Forecast','Lower95','Upper95'});

disp(' ')
disp('Forecast table')
disp(ResultTable)