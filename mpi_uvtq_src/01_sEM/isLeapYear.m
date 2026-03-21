function isLeap = isLeapYear(year)
    % isLeapYear returns true if the given year is a leap year, otherwise false
    %
    % Input:
    %   year - A numeric value representing the year
    %
    % Output:
    %   isLeap - A logical value, true if the year is a leap year, otherwise false

    if mod(year, 4) ~= 0
        isLeap = false; % Not divisible by 4, not a leap year
    elseif mod(year, 100) ~= 0
        isLeap = true; % Divisible by 4 but not by 100, is a leap year
    elseif mod(year, 400) == 0
        isLeap = true; % Divisible by 4, by 100, and by 400, is a leap year
    else
        isLeap = false; % Divisible by 4, by 100 but not by 400, not a leap year
    end
end