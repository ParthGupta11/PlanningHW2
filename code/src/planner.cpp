/*=================================================================
 *
 * planner.cpp
 *
 *=================================================================*/
#include <math.h>
#include <random>
#include <vector>
#include <array>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <queue>
#include <chrono>

#include <tuple>
#include <string>
#include <stdexcept>
#include <regex>	// For regex and split logic
#include <iostream> // cout, endl
#include <fstream>	// For reading/writing files
#include <assert.h>

/* Input Arguments */
#define MAP_IN prhs[0]
#define ARMSTART_IN prhs[1]
#define ARMGOAL_IN prhs[2]
#define PLANNER_ID_IN prhs[3]

/* Planner Ids */
#define RRT 0
#define RRTCONNECT 1
#define RRTSTAR 2
#define PRM 3
#define GENERATE_CONFIGS 4

/* Output Arguments */
#define PLAN_OUT plhs[0]
#define PLANLENGTH_OUT plhs[1]

#define GETMAPINDEX(X, Y, XSIZE, YSIZE) (Y * XSIZE + X)

#if !defined(MAX)
#define MAX(A, B) ((A) > (B) ? (A) : (B))
#endif

#if !defined(MIN)
#define MIN(A, B) ((A) < (B) ? (A) : (B))
#endif

#define PI 3.141592654

// the length of each link in the arm
#define LINKLENGTH_CELLS 10

#ifndef MAPS_DIR
#define MAPS_DIR "../maps"
#endif
#ifndef OUTPUT_DIR
#define OUTPUT_DIR "../output"
#endif

// Some potentially helpful imports
using std::array;
using std::cout;
using std::endl;
using std::make_tuple;
using std::runtime_error;
using std::string;
using std::tie;
using std::tuple;
using std::vector;

//*******************************************************************************************************************//
//                                                                                                                   //
//                                                GIVEN FUNCTIONS                                                    //
//                                                                                                                   //
//*******************************************************************************************************************//

/// @brief
/// @param filepath
/// @return map, x_size, y_size
tuple<double *, int, int> loadMap(string filepath)
{
	std::FILE *f = fopen(filepath.c_str(), "r");
	if (f)
	{
	}
	else
	{
		printf("Opening file failed! \n");
		throw runtime_error("Opening map file failed!");
	}
	int height, width;
	if (fscanf(f, "height %d\nwidth %d\n", &height, &width) != 2)
	{
		throw runtime_error("Invalid loadMap parsing map metadata");
	}

	////// Go through file and add to m_occupancy
	double *map = new double[height * width];

	double cx, cy, cz;
	for (int y = 0; y < height; y++)
	{
		for (int x = 0; x < width; x++)
		{
			char c;
			do
			{
				if (fscanf(f, "%c", &c) != 1)
				{
					throw runtime_error("Invalid parsing individual map data");
				}
			} while (isspace(c));
			if (!(c == '0'))
			{
				map[y + x * width] = 1; // Note transposed from visual
			}
			else
			{
				map[y + x * width] = 0;
			}
		}
	}
	fclose(f);
	return make_tuple(map, width, height);
}

// Splits string based on deliminator
vector<string> split(const string &str, const string &delim)
{
	// https://stackoverflow.com/questions/14265581/parse-split-a-string-in-c-using-string-delimiter-standard-c/64886763#64886763
	const std::regex ws_re(delim);
	return {std::sregex_token_iterator(str.begin(), str.end(), ws_re, -1), std::sregex_token_iterator()};
}

double *doubleArrayFromString(string str)
{
	vector<string> vals = split(str, ",");
	double *ans = new double[vals.size()];
	for (int i = 0; i < vals.size(); ++i)
	{
		ans[i] = std::stod(vals[i]);
	}
	return ans;
}

bool equalDoubleArrays(double *v1, double *v2, int size)
{
	for (int i = 0; i < size; ++i)
	{
		if (abs(v1[i] - v2[i]) > 1e-3)
		{
			return false;
		}
	}
	return true;
}

typedef struct
{
	int X1, Y1;
	int X2, Y2;
	int Increment;
	int UsingYIndex;
	int DeltaX, DeltaY;
	int DTerm;
	int IncrE, IncrNE;
	int XIndex, YIndex;
	int Flipped;
} bresenham_param_t;

void ContXY2Cell(double x, double y, short unsigned int *pX, short unsigned int *pY, int x_size, int y_size)
{
	double cellsize = 1.0;
	// take the nearest cell
	*pX = (int)(x / (double)(cellsize));
	if (x < 0)
		*pX = 0;
	if (*pX >= x_size)
		*pX = x_size - 1;

	*pY = (int)(y / (double)(cellsize));
	if (y < 0)
		*pY = 0;
	if (*pY >= y_size)
		*pY = y_size - 1;
}

void get_bresenham_parameters(int p1x, int p1y, int p2x, int p2y, bresenham_param_t *params)
{
	params->UsingYIndex = 0;

	if (fabs((double)(p2y - p1y) / (double)(p2x - p1x)) > 1)
		(params->UsingYIndex)++;

	if (params->UsingYIndex)
	{
		params->Y1 = p1x;
		params->X1 = p1y;
		params->Y2 = p2x;
		params->X2 = p2y;
	}
	else
	{
		params->X1 = p1x;
		params->Y1 = p1y;
		params->X2 = p2x;
		params->Y2 = p2y;
	}

	if ((p2x - p1x) * (p2y - p1y) < 0)
	{
		params->Flipped = 1;
		params->Y1 = -params->Y1;
		params->Y2 = -params->Y2;
	}
	else
		params->Flipped = 0;

	if (params->X2 > params->X1)
		params->Increment = 1;
	else
		params->Increment = -1;

	params->DeltaX = params->X2 - params->X1;
	params->DeltaY = params->Y2 - params->Y1;

	params->IncrE = 2 * params->DeltaY * params->Increment;
	params->IncrNE = 2 * (params->DeltaY - params->DeltaX) * params->Increment;
	params->DTerm = (2 * params->DeltaY - params->DeltaX) * params->Increment;

	params->XIndex = params->X1;
	params->YIndex = params->Y1;
}

void get_current_point(bresenham_param_t *params, int *x, int *y)
{
	if (params->UsingYIndex)
	{
		*y = params->XIndex;
		*x = params->YIndex;
		if (params->Flipped)
			*x = -*x;
	}
	else
	{
		*x = params->XIndex;
		*y = params->YIndex;
		if (params->Flipped)
			*y = -*y;
	}
}

int get_next_point(bresenham_param_t *params)
{
	if (params->XIndex == params->X2)
	{
		return 0;
	}
	params->XIndex += params->Increment;
	if (params->DTerm < 0 || (params->Increment < 0 && params->DTerm <= 0))
		params->DTerm += params->IncrE;
	else
	{
		params->DTerm += params->IncrNE;
		params->YIndex += params->Increment;
	}
	return 1;
}

int IsValidLineSegment(double x0, double y0, double x1, double y1, double *map,
					   int x_size, int y_size)
{
	bresenham_param_t params;
	int nX, nY;
	short unsigned int nX0, nY0, nX1, nY1;

	// printf("checking link <%f %f> to <%f %f>\n", x0,y0,x1,y1);

	// make sure the line segment is inside the environment
	if (x0 < 0 || x0 >= x_size ||
		x1 < 0 || x1 >= x_size ||
		y0 < 0 || y0 >= y_size ||
		y1 < 0 || y1 >= y_size)
		return 0;

	ContXY2Cell(x0, y0, &nX0, &nY0, x_size, y_size);
	ContXY2Cell(x1, y1, &nX1, &nY1, x_size, y_size);

	// printf("checking link <%d %d> to <%d %d>\n", nX0,nY0,nX1,nY1);

	// iterate through the points on the segment
	get_bresenham_parameters(nX0, nY0, nX1, nY1, &params);
	do
	{
		get_current_point(&params, &nX, &nY);
		if (map[GETMAPINDEX(nX, nY, x_size, y_size)] == 1)
			return 0;
	} while (get_next_point(&params));

	return 1;
}

int IsValidArmConfiguration(double *angles, int numofDOFs, double *map,
							int x_size, int y_size)
{
	double x0, y0, x1, y1;
	int i;

	// iterate through all the links starting with the base
	x1 = ((double)x_size) / 2.0;
	y1 = 0;
	for (i = 0; i < numofDOFs; i++)
	{
		// compute the corresponding line segment
		x0 = x1;
		y0 = y1;
		x1 = x0 + LINKLENGTH_CELLS * cos(2 * PI - angles[i]);
		y1 = y0 - LINKLENGTH_CELLS * sin(2 * PI - angles[i]);

		// check the validity of the corresponding line segment
		if (!IsValidLineSegment(x0, y0, x1, y1, map, x_size, y_size))
			return 0;
	}
	return 1;
}

bool localPlannerConnect(
	double *map,
	int x_size,
	int y_size,
	double *armstart_anglesV_rad,
	double *armgoal_anglesV_rad,
	int numofDOFs
)
{
	double distance = 0;
	int i, j;
	// Find the maximum distance
	for (j = 0; j < numofDOFs; j++)
	{
		if (distance < fabs(armstart_anglesV_rad[j] - armgoal_anglesV_rad[j]))
			distance = fabs(armstart_anglesV_rad[j] - armgoal_anglesV_rad[j]);
	}
	int numofsamples = (int)(distance / (PI / 50));

	// If the maximum distance is small, check if both configurations are valid
	if (numofsamples < 2)
	{
		// Check if both start and goal configurations are valid
		if (!IsValidArmConfiguration(armstart_anglesV_rad, numofDOFs, map, x_size, y_size) ||
			!IsValidArmConfiguration(armgoal_anglesV_rad, numofDOFs, map, x_size, y_size))
		{
			return false;
		}
		return true;
	}

	for (i = 0; i < numofsamples; i++)
	{
		double *config = (double *)malloc(numofDOFs * sizeof(double));
		for (j = 0; j < numofDOFs; j++)
		{
			// linear interpolation
			config[j] = armstart_anglesV_rad[j] + ((double)(i) / (numofsamples - 1)) * (armgoal_anglesV_rad[j] - armstart_anglesV_rad[j]);
		}
		if (!IsValidArmConfiguration(config, numofDOFs, map, x_size, y_size))
		{
			// printf("Cannot connect the two neighbors. Invalid arm configuration.\n");
			free(config);
			return false;
		}
		free(config);
	}

	return true;
}

// Node structure
struct Node
{
	double * joint_angles;
	std::vector<Node *> neighbors;
	double g_val;
	double h_val;
	double f_val;
	Node * parent;
};

size_t getHashKey(const double *joint_angles, int numofDOFs) {
	size_t seed = numofDOFs;
	for (int i = 0; i < numofDOFs; i++) {
		const double& angle = joint_angles[i];
		// Use std::hash on float and combine using a simple hash combine
		seed ^= std::hash<double>()(angle) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
	}
	return seed;
}

bool areNeighbors(const Node *node1, const Node *node2, double radius, int numofDOFs) {
	// Compute the euclidean distance between the two nodes
	double distance = 0;
	for(int i = 0; i < numofDOFs; i++){
		distance += pow(node1->joint_angles[i] - node2->joint_angles[i], 2);
	}
	distance = sqrt(distance);
	return distance <= radius;
}

Node * getNearestConnectableNode(double *map, int x_size, int y_size, const Node * node, const std::unordered_map<size_t, Node *> &graphSet, int numofDOFs){
    // Define a comparator for the priority queue (lower distance has higher priority)
    struct NodeDistanceCompare {
        const Node* targetNode;
        int numofDOFs;
        NodeDistanceCompare(const Node* node, int n) : targetNode(node), numofDOFs(n) {}
        bool operator()(const Node* a, const Node* b) const {
            double distA = 0, distB = 0;
            for (int i = 0; i < numofDOFs; ++i) {
                distA += pow(a->joint_angles[i] - targetNode->joint_angles[i], 2);
                distB += pow(b->joint_angles[i] - targetNode->joint_angles[i], 2);
            }
            return distA > distB; // smaller distance = higher priority
        }
    };

    std::priority_queue<Node*, std::vector<Node*>, NodeDistanceCompare>
        nearestQueue(NodeDistanceCompare(node, numofDOFs));

    for (const auto& pair : graphSet) {
        nearestQueue.push(pair.second);
    }

    while (!nearestQueue.empty()) {
        Node* nearest = nearestQueue.top();
        nearestQueue.pop();
        // Use localPlannerConnect to check if there is a collision-free connection
        // localPlannerConnect expects: map, x_size, y_size, config1, config2, numofDOFs
        if (localPlannerConnect(map, x_size, y_size, node->joint_angles, nearest->joint_angles, numofDOFs)) {
            return nearest;
        }
    }
    return nullptr;
}

Node * getNearestNode(const Node * node, const std::unordered_map<size_t, Node *> &graphSet, int numofDOFs){
	double minDistance = INFINITY;
	Node * nearestNode = nullptr;
	for(const auto& pair : graphSet){
		Node * otherNode = pair.second;
		double distance = 0;
		for(int i = 0; i < numofDOFs; i++){
			distance += pow(node->joint_angles[i] - otherNode->joint_angles[i], 2);
		}
		distance = sqrt(distance);
		if(distance < minDistance){
			minDistance = distance;
			nearestNode = otherNode;
		}
	}
	return nearestNode;
}

struct CompareNode
{
    bool operator()(const Node *a, const Node *b) const
    {
        return a->f_val > b->f_val; // lowest f at the top
    }
};

double getHeuristic(const Node *node, const Node *goal, int numofDOFs){
	double distance = 0;
	for(int i=0; i<numofDOFs; i++){
		distance += pow(node->joint_angles[i] - goal->joint_angles[i], 2);
	}
	return sqrt(distance);
}

double getGValue(const Node *node, const Node *goal, int numofDOFs){
	double distance = 0;
	for(int i=0; i<numofDOFs; i++){
		distance += pow(node->joint_angles[i] - goal->joint_angles[i], 2);
	}
	return sqrt(distance);
}

Node * getNewConfiguration(double *map, int x_size, int y_size, const Node *qNearest, const Node *qRand, int numofDOFs, double epsilon){
	// Walk along the edge from qNearest to qRand for epsilon distance
	// Stop if you reach qRand or reach an obstacle
	int i, j;
	// Find the maximum distance across different joint angles
	double distance = 0;
	for (j = 0; j < numofDOFs; j++)
	{
		if (distance < fabs(qNearest->joint_angles[j] - qRand->joint_angles[j]))
			distance = fabs(qNearest->joint_angles[j] - qRand->joint_angles[j]);
	}
	int numofsamples = (int)(distance / (PI / 40));

	if (numofsamples < 2){
		double* newAngles = new double[numofDOFs];
		for (int j = 0; j < numofDOFs; j++) {
			newAngles[j] = qRand->joint_angles[j];
		}
		Node* qNew = new Node{newAngles, {}};
		return qNew;
	}

	// Stores the farthest reachable configuration
	double *config = (double *)malloc(numofDOFs * sizeof(double));
	double* configTemp = (double *)malloc(numofDOFs * sizeof(double));

	bool isTrapped = true;

	// Walk along the edge from qNearest to qRand for epsilon distance
	for (i = 1; i < numofsamples; i++)
	{
		for (j = 0; j < numofDOFs; j++)
		{
			// linear interpolation
			configTemp[j] = qNearest->joint_angles[j] + ((double)(i) / (numofsamples - 1)) * (qRand->joint_angles[j] - qNearest->joint_angles[j]);
		}

		// Break if the distance is greater than epsilon
		double distance = 0;
		for(int j = 0; j < numofDOFs; j++){
			distance += pow(configTemp[j] - qNearest->joint_angles[j], 2);
		}
		distance = sqrt(distance);
		if(distance > epsilon){
			free(configTemp);
			break;
		}

		// Break if encountered an obstacle
		if (!IsValidArmConfiguration(configTemp, numofDOFs, map, x_size, y_size))
		{
			free(configTemp);
			break;
		}

		// Copy the configTemp to config
		for(int j = 0; j < numofDOFs; j++){
			config[j] = configTemp[j];
		}
		isTrapped = false;
	}

	if(isTrapped){
		return nullptr;
	}

	Node* qNew = new Node{config, {}};
	return qNew;
}

//*******************************************************************************************************************//
//                                                                                                                   //
//                                          DEFAULT PLANNER FUNCTION                                                 //
//                                                                                                                   //
//*******************************************************************************************************************//

void planner(
	double *map,
	int x_size,
	int y_size,
	double *armstart_anglesV_rad,
	double *armgoal_anglesV_rad,
	int numofDOFs,
	double ***plan,
	int *planlength)
{
	// no plan by default
	*plan = NULL;
	*planlength = 0;

	// for now just do straight interpolation between start and goal checking for the validity of samples

	double distance = 0;
	int i, j;
	// Find the maximum distance
	for (j = 0; j < numofDOFs; j++)
	{
		if (distance < fabs(armstart_anglesV_rad[j] - armgoal_anglesV_rad[j]))
			distance = fabs(armstart_anglesV_rad[j] - armgoal_anglesV_rad[j]);
	}
	int numofsamples = (int)(distance / (PI / 20));

	// Q: Do we move by PI/20 each time?

	// If the maximum distance is small, consider the arm to be already at the goal
	if (numofsamples < 2)
	{
		printf("the arm is already at the goal\n");
		return;
	}

	*plan = (double **)malloc(numofsamples * sizeof(double *));
	int firstinvalidconf = 1;
	for (i = 0; i < numofsamples; i++)
	{
		(*plan)[i] = (double *)malloc(numofDOFs * sizeof(double));
		for (j = 0; j < numofDOFs; j++)
		{
			// linear interpolation
			(*plan)[i][j] = armstart_anglesV_rad[j] + ((double)(i) / (numofsamples - 1)) * (armgoal_anglesV_rad[j] - armstart_anglesV_rad[j]);
		}
		if (!IsValidArmConfiguration((*plan)[i], numofDOFs, map, x_size, y_size) && firstinvalidconf)
		{
			firstinvalidconf = 1;
			printf("ERROR: Invalid arm configuration!!!\n");
		}
	}
	*planlength = numofsamples;

	return;
}

//*******************************************************************************************************************//
//                                                                                                                   //
//                                              RRT IMPLEMENTATION                                                   //
//                                                                                                                   //
//*******************************************************************************************************************//

static void plannerRRT(
	double *map,
	int x_size,
	int y_size,
	double *armstart_anglesV_rad,
	double *armgoal_anglesV_rad,
	int numofDOFs,
	double ***plan,
	int *planlength)
{

	// Get starting time
	auto start = std::chrono::high_resolution_clock::now();

	const double epsilon = PI/5;
	const int maxIterations = 1e5;
	const double goalRadius = PI/20;
	const float goalConditionProb = 0.25;

	*plan = NULL;
	*planlength = 0;

	unsigned int prm_seed = 42; // change this value to set a different seed
	std::mt19937 gen(prm_seed);
	std::uniform_real_distribution<> uniformDist(0, 2.0 * PI);
	std::uniform_real_distribution<> goalProbDist(0.0, 1.0);

	std::unordered_map<size_t, Node *> graphSet;

	// Initialize the graph
	Node* startNode = new Node{armstart_anglesV_rad, {}};
	graphSet[getHashKey(armstart_anglesV_rad, numofDOFs)] = startNode;

	Node* goalNode = new Node{armgoal_anglesV_rad, {}};

	while(graphSet.size() < maxIterations){

		// printf("\rRRT Graph Size: %d", (int)graphSet.size());
		// fflush(stdout);

		// Randomly sample a configuration with goal conditioning
		double * randConfig = new double [numofDOFs];
		if(goalProbDist(gen) < goalConditionProb){
			for(int i=0; i<numofDOFs; i++){
				randConfig[i] = armgoal_anglesV_rad[i];
			}
			// cout << "Sampled goal configuration" << endl;
		} else {
			for(int i=0; i<numofDOFs; i++){
				randConfig[i] = uniformDist(gen);
			}
		}

		Node * qRand = new Node{randConfig, {}};
		Node * qNearest = getNearestNode(qRand, graphSet, numofDOFs);
		Node * qNew = getNewConfiguration(map, x_size, y_size, qNearest, qRand, numofDOFs, epsilon);

		// Free the temporary randConfig since qRand now owns it
		delete[] randConfig;
		delete qRand;

		if(qNew == nullptr){
			// cout << "qNearest is trapped for qRand" << endl;
			continue;
		}

		// Add qNew to graph
		qNew->parent = qNearest;
		graphSet[getHashKey(qNew->joint_angles, numofDOFs)] = qNew;


		// Check if qNew is near the goal
		double distance = 0;
		for(int i=0; i<numofDOFs; i++){
			distance += pow(qNew->joint_angles[i] - armgoal_anglesV_rad[i], 2);
		}
		distance = sqrt(distance);
		if(distance < goalRadius){
			cout << "Found path between start and goal" << endl;
			goalNode->parent = qNew;
			Node* curr = goalNode;

			// Find the length of the path
			int pathLength = 0;
			while(curr != nullptr){
				curr = curr->parent;
				pathLength++;
			}

			// Allocate memory for the plan
			*plan = (double **)malloc(pathLength * sizeof(double *));
			*planlength = pathLength;

			// Reconstruct the path
			curr = goalNode;
			for(int i = pathLength - 1; i >= 0; i--){
				(*plan)[i] = (double *)malloc(numofDOFs * sizeof(double));
				for(int j = 0; j < numofDOFs; j++){
					(*plan)[i][j] = curr->joint_angles[j];
				}
				curr = curr->parent;
			}


			// Get ending time
			auto end = std::chrono::high_resolution_clock::now();
			auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
			cout << "RRT Time: " << duration.count() << " milliseconds" << endl;

			std::cout << "VERTICES_GENERATED: " << graphSet.size() << std::endl;

			return;
		}

	}
}

//*******************************************************************************************************************//
//                                                                                                                   //
//                                         RRT CONNECT IMPLEMENTATION                                                //
//                                                                                                                   //
//*******************************************************************************************************************//

static void plannerRRTConnect(
	double *map,
	int x_size,
	int y_size,
	double *armstart_anglesV_rad,
	double *armgoal_anglesV_rad,
	int numofDOFs,
	double ***plan,
	int *planlength)
{

	// Get starting time
	auto start = std::chrono::high_resolution_clock::now();

	const int maxIterations = 1e5;
	const double epsilon = PI/10;

	*plan = NULL;
	*planlength = 0;

	unsigned int prm_seed = 42;
	std::mt19937 gen(prm_seed);
	std::uniform_real_distribution<> uniformDist(0, 2.0 * PI);

	// Initialize the graph
	std::unordered_map<size_t, Node *> startGraphSet;
	std::unordered_map<size_t, Node *> goalGraphSet;
	Node* startNode = new Node{armstart_anglesV_rad, {}};
	Node* goalNode = new Node{armgoal_anglesV_rad, {}};
	startGraphSet[getHashKey(armstart_anglesV_rad, numofDOFs)] = startNode;
	goalGraphSet[getHashKey(armgoal_anglesV_rad, numofDOFs)] = goalNode;

	// To implement swapping
	std::unordered_map<size_t, Node *> * treeA = &startGraphSet;
	std::unordered_map<size_t, Node *> * treeB = &goalGraphSet;
	Node* rootA = startNode;
	Node* rootB = goalNode;

	// cout << "Starting RRT Connect" << endl;

	while(startGraphSet.size() < maxIterations && goalGraphSet.size() < maxIterations){

		// cout << "RRT Connect Graph Size: " << (int)startGraphSet.size() + (int)goalGraphSet.size() << endl;
		// printf("\rRRT Connect Graph Size: %d", (int)startGraphSet.size() + (int)goalGraphSet.size());

		// Randomly sample a configuration
		double * randConfig = new double [numofDOFs];
		for(int i=0; i<numofDOFs; i++){
			randConfig[i] = uniformDist(gen);
		}
		Node * qRand = new Node{randConfig, {}};
		// cout << "Sampled random configuration" << endl;

		// Get the nearest node in the tree
		Node * qNearestA = getNearestNode(qRand, *treeA, numofDOFs);
		// cout << "Got nearest node in treeA" << endl;

		// Try extending the treeA with qRand
		Node * qNewA = getNewConfiguration(map, x_size, y_size, qNearestA, qRand, numofDOFs, epsilon);
		// cout << "Got new configuration in treeA" << endl;

		// If unable to extend treeA, swap trees and try again
		if(qNewA == nullptr){
			// cout << "qNearest is trapped for qRand" << endl;
			std::swap(treeA, treeB);
			std::swap(rootA, rootB);
			continue;
		}

		// Add qNew to treeA
		qNewA->parent = qNearestA;
		(*treeA)[getHashKey(qNewA->joint_angles, numofDOFs)] = qNewA;
		qNearestA->neighbors.push_back(qNewA);
		qNewA->neighbors.push_back(qNearestA);
		// cout << "Added qNewA to treeA" << endl;

		// Connect qNew to treeB
		bool treesConnected = false;
		Node* qNewBConnected = nullptr;

		int debug_i = 0;
		while(true){
			debug_i++;
			// if(debug_i == 10){
			// 	break;
			// }
			Node * qNearestB = getNearestNode(qNewA, *treeB, numofDOFs);
			Node * qNewB = getNewConfiguration(map, x_size, y_size, qNearestB, qNewA, numofDOFs, epsilon);

			// Check if treeB is trapped for qNew
			if(qNewB == nullptr){
				// cout << "qNearestB is trapped for qNewA" << endl;
				break;
			}

			// Print entire qNearestB
			// cout << "qNearestB: ";
			// for(int i=0; i<numofDOFs; i++){
			// 	cout << qNearestB->joint_angles[i] << " ";
			// }
			// cout << endl;

			// Print entire qNewB
			// cout << "qNewB: ";
			// for(int i=0; i<numofDOFs; i++){
			// 	cout << qNewB->joint_angles[i] << " ";
			// }
			// cout << endl;

			// Print the distance between qNewA and qNewB
			double distance = 0;
			for(int i=0; i<numofDOFs; i++){
				distance += pow(qNewA->joint_angles[i] - qNewB->joint_angles[i], 2);
			}
			distance = sqrt(distance);
			// cout << "Distance between qNewA and qNewB: " << distance << endl;

			// Add qNewB to treeB
			qNewB->parent = qNearestB;
			(*treeB)[getHashKey(qNewB->joint_angles, numofDOFs)] = qNewB;
			qNearestB->neighbors.push_back(qNewB);
			qNewB->neighbors.push_back(qNearestB);

			// Check if qNewB is near qNewA
			if(equalDoubleArrays(qNewA->joint_angles, qNewB->joint_angles, numofDOFs)){
				cout << "Connected qNewA and qNewB" << endl;
				treesConnected = true;
				qNewBConnected = qNewB;
				break;
			}
		}
		// cout << "Extended treeB with qNewA" << endl;

		if(treesConnected){
			// Find length from NewA to rootA
			int pathLengthA = 0;
			Node* currA = qNewA;
			while(currA != nullptr){
				currA = currA->parent;
				pathLengthA++;
			}
			// cout << "Path length from qNewA to rootA: " << pathLengthA << endl;

			// Find length from NewB to rootB
			int pathLengthB = 0;
			Node* currB = qNewBConnected;
			while(currB != nullptr){
				currB = currB->parent;
				pathLengthB++;
			}
			// cout << "Path length from qNewBConnected to rootB: " << pathLengthB << endl;
			*planlength = pathLengthA + pathLengthB;

			// Find the path
			*plan = (double **)malloc((*planlength) * sizeof(double *));
			cout << "Plan length: " << *planlength << endl;
			// Ensure treeA has start node
			if(rootA != startNode){
				std::swap(treeA, treeB);
				std::swap(rootA, rootB);
				std::swap(pathLengthA, pathLengthB);
				std::swap(qNewA, qNewBConnected);
				cout << "Swapped trees and roots" << endl;
			}

			// Add path from start to qNewA to plan
			Node* curr = qNewA;
			for(int i = pathLengthA - 1; i >= 0; i--){
				(*plan)[i] = (double *)malloc(numofDOFs * sizeof(double));
				for(int j = 0; j < numofDOFs; j++){
					(*plan)[i][j] = curr->joint_angles[j];
				}
				curr = curr->parent;
			}
			cout << "Added path from start to qNewA to plan" << endl;

			// Add path from qNewBConnected to goal to plan
			curr = qNewBConnected;
			for(int i = pathLengthA; i < *planlength; i++){
				(*plan)[i] = (double *)malloc(numofDOFs * sizeof(double));
				for(int j = 0; j < numofDOFs; j++){
					(*plan)[i][j] = curr->joint_angles[j];
				}
				curr = curr->parent;
			}
			cout << "Added path from qNewBConnected to goal to plan" << endl;
			cout << "Found path between start and goal" << endl;

			// Get ending time
			auto end = std::chrono::high_resolution_clock::now();
			auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
			cout << "RRT Connect Time: " << duration.count() << " milliseconds" << endl;

			// Print the combined number of vertices generated
			std::cout << "VERTICES_GENERATED: " << startGraphSet.size() + goalGraphSet.size() << std::endl;

			return;
		}

		std::swap(treeA, treeB);
		std::swap(rootA, rootB);
	}
}

//*******************************************************************************************************************//
//                                                                                                                   //
//                                           RRT STAR IMPLEMENTATION                                                 //
//                                                                                                                   //
//*******************************************************************************************************************//

static void plannerRRTStar(
	double *map,
	int x_size,
	int y_size,
	double *armstart_anglesV_rad,
	double *armgoal_anglesV_rad,
	int numofDOFs,
	double ***plan,
	int *planlength)
{
	// Get starting time
	auto start = std::chrono::high_resolution_clock::now();

	const int maxIterations = 1e5;
	const double epsilon = PI/5;
	const double goalRadius = PI/20;
	const float goalConditionProb = 0.25;
	const double rewireRadius = PI/5; // Radius for finding near neighbors for rewiring

	*plan = NULL;
	*planlength = 0;

	unsigned int prm_seed = 42; // change this value to set a different seed
	std::mt19937 gen(prm_seed);
	std::uniform_real_distribution<> uniformDist(0, 2.0 * PI);
	std::uniform_real_distribution<> goalProbDist(0.0, 1.0);

	// Initialize the graph
	std::unordered_map<size_t, Node *> graphSet;
	Node* startNode = new Node{armstart_anglesV_rad, {}};
	startNode->g_val = 0.0;
	graphSet[getHashKey(armstart_anglesV_rad, numofDOFs)] = startNode;

	Node* goalNode = new Node{armgoal_anglesV_rad, {}};

	while(graphSet.size() < maxIterations){

		printf("\rRRT Star Graph Size: %d", (int)graphSet.size());
		fflush(stdout);

		// Randomly sample a configuration with goal conditioning
		double * randConfig = new double [numofDOFs];
		if(goalProbDist(gen) < goalConditionProb){
			for(int i=0; i<numofDOFs; i++){
				randConfig[i] = armgoal_anglesV_rad[i];
			}
		} else {
			for(int i=0; i<numofDOFs; i++){
				randConfig[i] = uniformDist(gen);
			}
		}

		Node * qRand = new Node{randConfig, {}};
		Node * qNearest = getNearestNode(qRand, graphSet, numofDOFs);
		Node * qNew = getNewConfiguration(map, x_size, y_size, qNearest, qRand, numofDOFs, epsilon);

		if(qNew == nullptr){
			continue;
		}

		// Find near neighbors for potential rewiring
		std::vector<Node*> nearNodes;
		for(const auto& pair : graphSet){
			Node* node = pair.second;
			double distance = 0;
			for(int i=0; i<numofDOFs; i++){
				distance += pow(node->joint_angles[i] - qNew->joint_angles[i], 2);
			}
			distance = sqrt(distance);
			if(distance <= rewireRadius){
				nearNodes.push_back(node);
			}
		}

		// Find the best parent for qNew (lowest cost path)
		Node* bestParent = qNearest;
		double bestCost = qNearest->g_val + getGValue(qNearest, qNew, numofDOFs);

		for(Node* nearNode : nearNodes){
			if(localPlannerConnect(map, x_size, y_size, nearNode->joint_angles, qNew->joint_angles, numofDOFs)){
				double cost = nearNode->g_val + getGValue(nearNode, qNew, numofDOFs);
				if(cost < bestCost){
					bestCost = cost;
					bestParent = nearNode;
				}
			}
		}

		// Add qNew to the graph
		qNew->parent = bestParent;
		qNew->g_val = bestCost;
		graphSet[getHashKey(qNew->joint_angles, numofDOFs)] = qNew;

		// Rewire near neighbors
		for(Node* nearNode : nearNodes){
			if(nearNode == bestParent) continue;

			if(localPlannerConnect(map, x_size, y_size, qNew->joint_angles, nearNode->joint_angles, numofDOFs)){
				double newCost = qNew->g_val + getGValue(qNew, nearNode, numofDOFs);
				if(newCost < nearNode->g_val){
					// Update parent and cost
					nearNode->parent = qNew;
					nearNode->g_val = newCost;
				}
			}
		}

		// Check if qNew is near the goal
		double distance = 0;
		for(int i=0; i<numofDOFs; i++){
			distance += pow(qNew->joint_angles[i] - armgoal_anglesV_rad[i], 2);
		}
		distance = sqrt(distance);
		if(distance < goalRadius){
			cout << "Found path between start and goal" << endl;
			goalNode->parent = qNew;
			Node* curr = goalNode;

			// Find the length of the path
			int pathLength = 0;
			while(curr != nullptr){
				curr = curr->parent;
				pathLength++;
			}

			// Allocate memory for the plan
			*plan = (double **)malloc(pathLength * sizeof(double *));
			*planlength = pathLength;

			// Reconstruct the path
			curr = goalNode;
			for(int i = pathLength - 1; i >= 0; i--){
				(*plan)[i] = (double *)malloc(numofDOFs * sizeof(double));
				for(int j = 0; j < numofDOFs; j++){
					(*plan)[i][j] = curr->joint_angles[j];
				}
				curr = curr->parent;
			}

			// Get ending time
			auto end = std::chrono::high_resolution_clock::now();
			auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
			cout << "RRT Star Time: " << duration.count() << " milliseconds" << endl;

			// Print the combined number of vertices generated
			std::cout << "VERTICES_GENERATED: " << graphSet.size() << std::endl;

			return;
		}
	}
}

//*******************************************************************************************************************//
//                                                                                                                   //
//                                              PRM IMPLEMENTATION                                                   //
//                                                                                                                   //
//*******************************************************************************************************************//

void preprocessPRM(
	double *map,
	int x_size,
	int y_size,
	double *armstart_anglesV_rad,
	double *armgoal_anglesV_rad,
	std::unordered_map<size_t, Node *> &graphSet,
	int addCount,
	int maxBranchingFactor,
	double neighborRadius,
	std::mt19937 gen,
	std::uniform_real_distribution<> uniformDist,
	int numofDOFs){

	// Build a graph (pre-processing step)
	while(graphSet.size() < addCount){

		// printf("\rBuilding graph with %d nodes", (int)graphSet.size());
		// fflush(stdout);

		// Sample random configuration
		double * randConfig = new double [numofDOFs];
		for(int i=0; i<numofDOFs; i++){
			randConfig[i] = uniformDist(gen);
		}

		// Check if free from collisions
		if(!IsValidArmConfiguration(randConfig, numofDOFs, map, x_size, y_size)){
			continue;
		}

		Node * newNode = new Node{randConfig, {}};
		graphSet[getHashKey(newNode->joint_angles, numofDOFs)] = newNode;

		// Iterate over the existing nodes in the graph
		for(auto it = graphSet.begin(); it != graphSet.end() && newNode->neighbors.size() < maxBranchingFactor; it++){
			Node * existingNode = it->second;
			if(!areNeighbors(existingNode, newNode, neighborRadius, numofDOFs)){
				continue;
			}

			// Limit the branching factor of neighbor nodes
			if(existingNode->neighbors.size() >= maxBranchingFactor){
				continue;
			}

			// Check if we can connect existingNode and newNode
			if(!localPlannerConnect(map, x_size, y_size, existingNode->joint_angles, newNode->joint_angles, numofDOFs)){
				continue;
			}

			existingNode->neighbors.push_back(newNode);
			newNode->neighbors.push_back(existingNode);
		}
	}

}



static void plannerPRM(
	double *map,
	int x_size,
	int y_size,
	double *armstart_anglesV_rad,
	double *armgoal_anglesV_rad,
	int numofDOFs,
	double ***plan,
	int *planlength)
{

	auto start = std::chrono::high_resolution_clock::now();

	const double neighborRadius = PI/3;
	const int maxBranchingFactor = 15;
	const int initialNodesCount = 10000;
	const int addCount = 1000;

	unsigned int prm_seed = 42;
	std::mt19937 gen(prm_seed);
	std::uniform_real_distribution<> uniformDist(0, 2.0 * PI);

	std::unordered_map<size_t, Node *> graphSet;

	preprocessPRM(
		map,
		x_size,
		y_size,
		armstart_anglesV_rad,
		armgoal_anglesV_rad,
		graphSet,
		initialNodesCount,
		maxBranchingFactor,
		neighborRadius,
		gen,
		uniformDist,
		numofDOFs
	);

	// Find path from start to goal (Query step)
	Node * startNode = new Node{armstart_anglesV_rad, {}};
	Node * goalNode = new Node{armgoal_anglesV_rad, {}};

	// Connect start to the nearest node
	Node * startNearestNode = getNearestConnectableNode(map, x_size, y_size, startNode, graphSet, numofDOFs);
	if(startNearestNode == nullptr){
		cout << "No nearest connectable node found for start" << endl;
		return;
	}
	startNode->neighbors.push_back(startNearestNode);
	startNearestNode->neighbors.push_back(startNode);
	cout << "Connected (";
	for(int i = 0; i < numofDOFs; i++) {
		cout << startNode->joint_angles[i];
		if(i != numofDOFs-1) cout << ", ";
	}
	cout << ") and (";
	for(int i = 0; i < numofDOFs; i++) {
		cout << startNearestNode->joint_angles[i];
		if(i != numofDOFs-1) cout << ", ";
	}
	cout << ")" << endl;


	// Connect goal to the nearest node
	Node * goalNearestNode = getNearestConnectableNode(map, x_size, y_size, goalNode, graphSet, numofDOFs);
	if(goalNearestNode == nullptr){
		cout << "No nearest connectable node found for goal" << endl;
		return;
	}
	goalNode->neighbors.push_back(goalNearestNode);
	goalNearestNode->neighbors.push_back(goalNode);
	cout << "Connected (";
	for(int i = 0; i < numofDOFs; i++) {
		cout << goalNode->joint_angles[i];
		if(i != numofDOFs-1) cout << ", ";
	}
	cout << ") and (";
	for(int i = 0; i < numofDOFs; i++) {
		cout << goalNearestNode->joint_angles[i];
		if(i != numofDOFs-1) cout << ", ";
	}
	cout << ")" << endl;


	// Add goal and start nodes to graph
	graphSet[getHashKey(armgoal_anglesV_rad, numofDOFs)] = goalNode;
	graphSet[getHashKey(armstart_anglesV_rad, numofDOFs)] = startNode;

	// Do A* search
	std::priority_queue<Node *, std::vector<Node *>, CompareNode> openSet;
	std::unordered_set<size_t> closedSet;
	std::unordered_map<size_t, double> bestGVals;

	// Configure the start node
	startNode->g_val = 0;
	startNode->h_val = getHeuristic(startNode, goalNode, numofDOFs);
	startNode->f_val = startNode->g_val + startNode->h_val;
	openSet.push(startNode);
	bestGVals[getHashKey(startNode->joint_angles, numofDOFs)] = startNode->g_val;

	// Count path length
	int pathLength = 0;

	// Print the start joint angles
	printf("Start joint angles: ");
	for(int i = 0; i < numofDOFs; i++){
		printf("%.3f ", startNode->joint_angles[i]);
	}
	printf("\n");

	// Print the goal joint angles
	printf("Goal joint angles: ");
	for(int i = 0; i < numofDOFs; i++){
		printf("%.3f ", goalNode->joint_angles[i]);
	}
	printf("\n");

	bool found_path = false;
	while(!openSet.empty()){


		// printf("\rA* Search Progress: %d", (int)openSet.size());
		// fflush(stdout);

		// Pop the state with lowest f value
		Node* currentNode = openSet.top();
		openSet.pop();

		std::size_t currentNodeKey = getHashKey(currentNode->joint_angles, numofDOFs);

		// Skip if already in closed set
		if (closedSet.count(currentNodeKey) > 0) {
            continue;
        }

		// Lazy deletion: Skip if this state has a higher g value than the best known g value
        if (bestGVals.find(currentNodeKey) != bestGVals.end() && currentNode->g_val > bestGVals[currentNodeKey]) {
            continue;
        }

		// Check if we reached the goal
        if(currentNode == goalNode){
			printf("Found path between start and goal\n");
			Node* curr = currentNode;
			pathLength++;
            while(curr->parent != nullptr) {
                curr = curr->parent;
				pathLength++;
				printf("\rPath length: %d", pathLength);
            }
			found_path = true;
            break;
		}

		// Add neighbors to open list
        for (Node* neighbor : currentNode->neighbors)
        {
            std::size_t neighborKey = getHashKey(neighbor->joint_angles, numofDOFs);

            // Skip if already in closed set
            if (closedSet.count(neighborKey) > 0)
            {
                continue;
            }

            // Skip if neighbor is the current node (avoid self-loops)
            if (neighbor == currentNode)
            {
                continue;
            }

            float newG = currentNode->g_val + getGValue(currentNode, neighbor, numofDOFs);
            float newH = getHeuristic(neighbor, goalNode, numofDOFs);
            float newF = newG + newH;

            // If this state is already in open list with a better g value, skip
            if (bestGVals.find(neighborKey) != bestGVals.end() && newG >= bestGVals[neighborKey])
            {
                continue;
            }

            // Create the new state and add to open list
            neighbor->g_val = newG;
            neighbor->h_val = newH;
            neighbor->f_val = newF;
            neighbor->parent = currentNode;

            openSet.push(neighbor);
            bestGVals[neighborKey] = newG;
        }

		// Add current state to closed set
		closedSet.insert(currentNodeKey);
		bestGVals[currentNodeKey] = currentNode->g_val;
	}

	if(!found_path){
		cout << "No path found between start and goal" << endl;
		return;
	}

	// Construct the path
	printf("Constructing path\n");
	*planlength = pathLength;
	*plan = (double **)malloc(pathLength * sizeof(double *));
	Node * currentNode = goalNode;
	for(int i = pathLength - 1; i >= 0; i--){
		(*plan)[i] = (double *)malloc(numofDOFs * sizeof(double));
		for(int j=0; j<numofDOFs; j++){
			(*plan)[i][j] = currentNode->joint_angles[j];
		}
		currentNode = currentNode->parent;
	}

	printf("Path length: %d\n", pathLength);
	// // Print the path
	// for(int i = 0; i < pathLength; i++){
	// 	for(int j = 0; j < numofDOFs; j++){
	// 		printf("%f ", (*plan)[i][j]);
	// 	}
	// 	printf("\n");
	// }

	auto end = std::chrono::high_resolution_clock::now();
	auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
	cout << "PRM Time: " << duration.count() << " milliseconds" << endl;

	std::cout << "VERTICES_GENERATED: " << initialNodesCount << std::endl;
}

void generateRandomConfigurations(double *map, int x_size, int y_size, int numofDOFs){

	// Set up random number generation
	unsigned int seed = 42;
	std::mt19937 gen(seed);
	std::uniform_real_distribution<> uniformDist(0, 2.0 * PI);

	// We will generate up to 10 valid start-goal pairs
	const int requiredPairs = 20;
	const int maxAttempts = 20000; // Prevent infinite loops
	int attempts = 0;
	int pairsFound = 0;

	std::cout << "Generating random start-goal pairs for " << numofDOFs << " DOFs..." << std::endl;

	// Open output file in append mode inside OUTPUT_DIR; include DOF count in filename
	std::string outDir = OUTPUT_DIR;
	std::string filename = "random_pairs_" + std::to_string(numofDOFs) + "DOF.txt";
	std::string filepath = outDir + "/" + filename;
	std::ofstream outputFile(filepath, std::ios::app);
	if(!outputFile.is_open()) {
		std::cout << "Error: Could not open file " << filepath << " for writing" << std::endl;
		return;
	}

	while(pairsFound < requiredPairs && attempts < maxAttempts) {
		attempts++;

		// Generate random start
		double *startConfig = new double[numofDOFs];
		for(int i = 0; i < numofDOFs; i++) {
			startConfig[i] = uniformDist(gen);
		}

		// Generate random goal
		double *goalConfig = new double[numofDOFs];
		for(int i = 0; i < numofDOFs; i++) {
			goalConfig[i] = uniformDist(gen);
		}

		bool startValid = IsValidArmConfiguration(startConfig, numofDOFs, map, x_size, y_size);
		bool goalValid = IsValidArmConfiguration(goalConfig, numofDOFs, map, x_size, y_size);

		if(startValid && goalValid) {
			// Append start and goal in a single row: start...,goal...
			for(int i = 0; i < numofDOFs; i++) {
				outputFile << startConfig[i];
				outputFile << ","; // separator between start and goal parts
			}
			for(int i = 0; i < numofDOFs; i++) {
				outputFile << goalConfig[i];
				if(i < numofDOFs - 1) outputFile << ",";
			}
			outputFile << std::endl;
			pairsFound++;
			std::cout << "Saved valid start-goal pair " << pairsFound << "/" << requiredPairs << std::endl;
		}

		delete[] startConfig;
		delete[] goalConfig;
	}

	if(pairsFound < requiredPairs) {
		std::cout << "Warning: Only found " << pairsFound << " valid start-goal pairs in " << attempts << " attempts" << std::endl;
	}

	outputFile.close();
	std::cout << "Saved to " << filepath << std::endl;
}

//*******************************************************************************************************************//
//                                                                                                                   //
//                                                MAIN FUNCTION                                                      //
//                                                                                                                   //
//*******************************************************************************************************************//

/** Your final solution will be graded by an grading script which will
 * send the default 6 arguments:
 *    map, numOfDOFs, commaSeparatedStartPos, commaSeparatedGoalPos,
 *    whichPlanner, outputFilePath
 * An example run after compiling and getting the planner.out executable
 * >> ./planner.out map1.txt 5 1.57,0.78,1.57,0.78,1.57 0.392,2.35,3.14,2.82,4.71 0 output.txt
 * See the hw handout for full information.
 * If you modify this for testing (e.g. to try out different hyper-parameters),
 * make sure it can run with the original 6 commands.
 * Programs that do not will automatically get a 0.
 * */
int main(int argc, char **argv)
{
	double *map;
	int x_size, y_size;

	std::string mapDirPath = MAPS_DIR;
	std::string mapFilePath = mapDirPath + "/" + argv[1];
	std::cout << "Reading problem definition from: " << mapFilePath << std::endl;
	tie(map, x_size, y_size) = loadMap(mapFilePath);
	const int numOfDOFs = std::stoi(argv[2]);
	double *startPos = doubleArrayFromString(argv[3]);
	double *goalPos = doubleArrayFromString(argv[4]);
	int whichPlanner = std::stoi(argv[5]);

	std::string outputDir = OUTPUT_DIR;
	string outputFile = outputDir + "/" + argv[6];
	std::cout << "Writing solution to: " << outputFile << std::endl;

	if (whichPlanner == GENERATE_CONFIGS)
	{
		// TODO: Generate random configurations
		generateRandomConfigurations(map, x_size, y_size, numOfDOFs);
		return 0;
	}

	if (!IsValidArmConfiguration(startPos, numOfDOFs, map, x_size, y_size) ||
		!IsValidArmConfiguration(goalPos, numOfDOFs, map, x_size, y_size))
	{
		throw runtime_error("Invalid start or goal configuration!\n");
	}

	///////////////////////////////////////
	//// Feel free to modify anything below. Be careful modifying anything above.

	double **plan = NULL;
	int planlength = 0;

	// Call the corresponding planner function
	if (whichPlanner == PRM)
	{
		plannerPRM(map, x_size, y_size, startPos, goalPos, numOfDOFs, &plan, &planlength);
	}
	else if (whichPlanner == RRT)
	{
		plannerRRT(map, x_size, y_size, startPos, goalPos, numOfDOFs, &plan, &planlength);
	}
	else if (whichPlanner == RRTCONNECT)
	{
		plannerRRTConnect(map, x_size, y_size, startPos, goalPos, numOfDOFs, &plan, &planlength);
	}
	else if (whichPlanner == RRTSTAR)
	{
		plannerRRTStar(map, x_size, y_size, startPos, goalPos, numOfDOFs, &plan, &planlength);
	}
	else
	{
		planner(map, x_size, y_size, startPos, goalPos, numOfDOFs, &plan, &planlength);
	}

	//// Feel free to modify anything above.
	//// If you modify something below, please change it back afterwards as my
	//// grading script will not work and you will recieve a 0.
	///////////////////////////////////////

	// Your solution's path should start with startPos and end with goalPos
	if (!equalDoubleArrays(plan[0], startPos, numOfDOFs) ||
		!equalDoubleArrays(plan[planlength - 1], goalPos, numOfDOFs))
	{
		throw std::runtime_error("Start or goal position not matching");
	}

	/** Saves the solution to output file
	 * Do not modify the output log file output format as it is required for visualization
	 * and for grading.
	 */
	std::ofstream m_log_fstream;
	m_log_fstream.open(outputFile, std::ios::trunc); // Creates new or replaces existing file
	if (!m_log_fstream.is_open())
	{
		throw std::runtime_error("Cannot open file");
	}
	m_log_fstream << mapFilePath << endl; // Write out map name first
	/// Then write out all the joint angles in the plan sequentially
	for (int i = 0; i < planlength; ++i)
	{
		for (int k = 0; k < numOfDOFs; ++k)
		{
			m_log_fstream << plan[i][k] << ",";
		}
		m_log_fstream << endl;
	}
}
