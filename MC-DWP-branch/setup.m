% cG WZ 260710

%% Select the experimental version
clear; close all; clc

trialID = "260710_1";

% Determine the project folders from this file so the repository can be
% cloned to any location without editing machine-specific paths.
setupFile = mfilename("fullpath");
branchFolder = fileparts(setupFile);
codeRoot = fileparts(branchFolder);
trialFolder  = fullfile(branchFolder, trialID);
utilsFolder  = fullfile(codeRoot, "utils");

%% Confirm that the folders exist

assert(isfolder(branchFolder), ...
    "Cannot find branch folder: %s", branchFolder);

assert(isfolder(trialFolder), ...
    "Cannot find trial folder: %s", trialFolder);

assert(isfolder(utilsFolder), ...
    "Cannot find utilities folder: %s", utilsFolder);

%% Reset previously added paths

restoredefaultpath;

%% Add only the requested folders

% Lower-priority folder added first
addpath(utilsFolder, "-begin");

% General MC-DWP working folder
addpath(branchFolder, "-begin");

% Today's version receives the highest added-path priority
addpath(genpath(trialFolder), "-begin");

%% Keep the requested current folder

cd(codeRoot);

%% Clear previously loaded functions

clear functions;
rehash;

%% Report the active setup

fprintf("Current folder:\n  %s\n\n", string(pwd));

fprintf("Added project folders, in priority order:\n");
fprintf("  1. %s\n", trialFolder);
fprintf("  2. %s\n", branchFolder);
fprintf("  3. %s\n", utilsFolder);
fprintf("\n");

%% check the path setting

fprintf("For example, the function below should come from the trialFolder.\n");
which load_efficiency -all
fprintf("\n");
    
