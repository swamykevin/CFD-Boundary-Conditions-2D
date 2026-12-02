function options = merge_options(defaults, userOptions)
%MERGE_OPTIONS Merge a user option structure into documented defaults.
%   OPTIONS = MERGE_OPTIONS(DEFAULTS, USEROPTIONS) copies values from
%   USEROPTIONS into DEFAULTS. Unknown fields are rejected so misspelled
%   option names do not silently change a verification run.

if nargin < 2 || isempty(userOptions)
    options = defaults;
    return
end

if ~isstruct(userOptions) || ~isscalar(userOptions)
    error('simpleFVM:InvalidOptions', ...
        'Options must be supplied as a scalar structure.');
end

options = defaults;
names = fieldnames(userOptions);
for k = 1:numel(names)
    name = names{k};
    if ~isfield(defaults,name)
        error('simpleFVM:UnknownOption', ...
            'Unknown option "%s".',name);
    end
    options.(name) = userOptions.(name);
end
end
