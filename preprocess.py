from dataclasses import dataclass
from collections import defaultdict
from pathlib import Path
from typing import Optional, Dict, List, Tuple, Set, Any
import csv
import json
import math
import statistics
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


MAX_GROUP_SIZE = 1000


@dataclass
class UserRecord:
    user_id: int
    time_str: str
    date_str: str
    lat: float
    lon: float
    location_id: str


@dataclass
class GroupInfo:
    group_id: int
    size: int
    group_type: str   # "coordinate" or "coordinate_date"
    lat: float
    lon: float
    date_str: Optional[str]


@dataclass
class GridInfo:
    grid_id: int
    grid_x: int
    grid_y: int
    size: int


def parse_date_from_time(time_str: str) -> str:
    return time_str.split("T")[0]


def read_graph_edges(edge_file: str) -> Tuple[List[Tuple[int, int]], Dict[int, int], Set[int]]:
    """
    图文件中的每一行已经是一条可直接输出的有向边 u v。
    若原始数据同时包含 v u，则无需在代码中再次手动补反向边。

    这里的 degree[x] 统计为节点 x 在图文件第一列中出现的次数。
    在“每条无向边已显式写成两条方向边”的数据里，这恰好等于 x 的邻居数。
    """
    input_edges = []
    degree = defaultdict(int)
    nodes = set()

    with open(edge_file, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            parts = line.split()
            if len(parts) < 2:
                continue

            u = int(parts[0])
            v = int(parts[1])

            input_edges.append((u, v))
            degree[u] += 1
            nodes.add(u)
            nodes.add(v)

    return input_edges, dict(degree), nodes


def build_directed_prob_edges(
    input_edges: List[Tuple[int, int]],
    degree: Dict[int, int]
) -> List[Tuple[int, int, float]]:
    """
    对图文件中的每一条现有边 u v，仅输出一次 u v 1/deg(v)。
    不再额外生成 v u；若数据中存在 v u，则会在读到那一行时自然输出。
    """
    directed_edges = []

    for u, v in input_edges:
        deg_v = degree.get(v, 0)
        if deg_v <= 0:
            continue
        prob_uv = 1.0 / deg_v
        directed_edges.append((u, v, prob_uv))

    return directed_edges


def read_checkin_data(
    checkin_file: str
) -> Tuple[
    Dict[int, List[UserRecord]],
    List[int],
    Set[int],
    Set[int],
    Dict[Tuple[float, float], Set[int]],
    Dict[Tuple[Tuple[float, float], str], Set[int]],
    Dict[int, Set[Tuple[float, float]]]
]:
    """
    读取并整理 check-in 数据（过滤 0,0 错误坐标）。

    返回：
        user_checkins_valid: user_id -> 按原始顺序保留的所有有效 check-in
        user_order: 用户在原始 check-in 中首次出现的顺序
        all_users_seen: check-in 中出现过的所有用户
        users_with_any_valid_coordinate: 至少有一条有效坐标记录的用户
        coord_to_users: coord -> 在任意有效 check-in 上出现过该坐标的用户集合
        coord_date_to_users: (coord, date) -> 用户集合
        user_to_coords: user -> 其出现过的有效坐标集合
    """
    user_checkins_valid = defaultdict(list)
    user_order = []
    seen_users = set()

    all_users_seen = set()
    users_with_any_valid_coordinate = set()

    coord_to_users = defaultdict(set)
    coord_date_to_users = defaultdict(set)
    user_to_coords = defaultdict(set)

    with open(checkin_file, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            parts = line.split()
            if len(parts) < 5:
                continue

            user_id = int(parts[0])
            time_str = parts[1]
            lat = float(parts[2])
            lon = float(parts[3])
            location_id = parts[4]

            all_users_seen.add(user_id)
            if user_id not in seen_users:
                seen_users.add(user_id)
                user_order.append(user_id)

            if lat == 0.0 and lon == 0.0:
                continue

            users_with_any_valid_coordinate.add(user_id)
            date_str = parse_date_from_time(time_str)

            rec = UserRecord(
                user_id=user_id,
                time_str=time_str,
                date_str=date_str,
                lat=lat,
                lon=lon,
                location_id=location_id
            )
            user_checkins_valid[user_id].append(rec)

            coord = (lat, lon)
            coord_to_users[coord].add(user_id)
            coord_date_to_users[(coord, date_str)].add(user_id)
            user_to_coords[user_id].add(coord)

    return (
        dict(user_checkins_valid),
        user_order,
        all_users_seen,
        users_with_any_valid_coordinate,
        dict(coord_to_users),
        dict(coord_date_to_users),
        dict(user_to_coords)
    )


def deduplicate_user_coord_sequence(checkins: List[UserRecord]) -> List[Tuple[float, float]]:
    """
    保留用户自身 check-in 顺序上的坐标尝试序列，但去掉重复坐标，
    避免在同一用户内部反复尝试同一个坐标。
    """
    result = []
    seen = set()
    for rec in checkins:
        coord = (rec.lat, rec.lon)
        if coord in seen:
            continue
        seen.add(coord)
        result.append(coord)
    return result


def build_coord_date_order_for_users(
    user_checkins_valid: Dict[int, List[UserRecord]]
) -> Dict[int, Dict[Tuple[float, float], List[str]]]:
    """
    对每个用户，记录其在某个 coord 下出现过的 date 顺序（去重，按原始顺序）。
    """
    user_coord_dates = {}

    for user_id, checkins in user_checkins_valid.items():
        coord_to_dates = defaultdict(list)
        seen_pairs = set()

        for rec in checkins:
            pair = ((rec.lat, rec.lon), rec.date_str)
            if pair in seen_pairs:
                continue
            seen_pairs.add(pair)
            coord_to_dates[(rec.lat, rec.lon)].append(rec.date_str)

        user_coord_dates[user_id] = dict(coord_to_dates)

    return user_coord_dates


def create_group(
    group_infos: List[GroupInfo],
    group_members: List[Tuple[int, int]],
    assigned_users: Set[int],
    next_group_id: int,
    users: List[int],
    group_type: str,
    lat: float,
    lon: float,
    date_str: Optional[str]
) -> int:
    gid = next_group_id

    group_infos.append(GroupInfo(
        group_id=gid,
        size=len(users),
        group_type=group_type,
        lat=lat,
        lon=lon,
        date_str=date_str
    ))

    for uid in users:
        group_members.append((gid, uid))
        assigned_users.add(uid)

    return gid + 1


def split_large_coord_group_by_date(
    seed_user: int,
    coord: Tuple[float, float],
    candidate_users: List[int],
    user_coord_dates: Dict[int, Dict[Tuple[float, float], List[str]]],
    coord_date_to_users: Dict[Tuple[Tuple[float, float], str], Set[int]],
    assigned_users: Set[int],
    group_infos: List[GroupInfo],
    group_members: List[Tuple[int, int]],
    next_group_id: int,
    max_group_size: int
) -> Tuple[bool, int, Dict[str, Any]]:
    """
    对超大 coord 组启用日期细分。

    返回：
        split_ok, next_group_id, split_trace

    其中 split_trace 记录本次日期细分诊断信息，供最终 singleton 分类使用。
    """
    lat, lon = coord
    seed_dates = user_coord_dates.get(seed_user, {}).get(coord, [])
    split_trace = {
        "attempted": True,
        "seed_dates_checked": len(seed_dates),
        "remaining_multi_date_candidates": 0,
        "failed_only_singletons": False
    }

    for date_str in seed_dates:
        sub_users = coord_date_to_users.get((coord, date_str), set())
        remaining_sub_users = [u for u in candidate_users if (u in sub_users and u not in assigned_users)]

        if len(remaining_sub_users) > 1:
            split_trace["remaining_multi_date_candidates"] += 1

        if len(remaining_sub_users) <= 1:
            continue

        if len(remaining_sub_users) <= max_group_size:
            next_group_id = create_group(
                group_infos=group_infos,
                group_members=group_members,
                assigned_users=assigned_users,
                next_group_id=next_group_id,
                users=remaining_sub_users,
                group_type="coordinate_date",
                lat=lat,
                lon=lon,
                date_str=date_str
            )
            return True, next_group_id, split_trace

        # 如果某个 (coord, date) 子组人数仍 > max_group_size，则再做固定大小切块。
        # 这样至少保证不会超过 max_group_size。
        chunk = sorted(remaining_sub_users)
        seed_group_created = False
        for start in range(0, len(chunk), max_group_size):
            part = chunk[start:start + max_group_size]
            if len(part) <= 1:
                continue

            next_group_id = create_group(
                group_infos=group_infos,
                group_members=group_members,
                assigned_users=assigned_users,
                next_group_id=next_group_id,
                users=part,
                group_type="coordinate_date",
                lat=lat,
                lon=lon,
                date_str=date_str
            )

            if seed_user in part:
                seed_group_created = True

        if seed_group_created:
            return True, next_group_id, split_trace

    if seed_dates:
        split_trace["failed_only_singletons"] = True

    return False, next_group_id, split_trace



def build_ordered_user_lists(
    user_order: List[int],
    coord_to_users: Dict[Tuple[float, float], Set[int]],
    coord_date_to_users: Dict[Tuple[Tuple[float, float], str], Set[int]]
) -> Tuple[
    Dict[Tuple[float, float], List[int]],
    Dict[Tuple[Tuple[float, float], str], List[int]],
    Dict[int, int]
]:
    user_rank = {uid: idx for idx, uid in enumerate(user_order)}
    default_rank = len(user_order) + 1

    coord_to_ordered_users = {}
    for coord, users in coord_to_users.items():
        coord_to_ordered_users[coord] = sorted(users, key=lambda u: user_rank.get(u, default_rank))

    coord_date_to_ordered_users = {}
    for key, users in coord_date_to_users.items():
        coord_date_to_ordered_users[key] = sorted(users, key=lambda u: user_rank.get(u, default_rank))

    return coord_to_ordered_users, coord_date_to_ordered_users, user_rank


def get_seed_chunk(users: List[int], seed_user: int, max_group_size: int) -> List[int]:
    if seed_user not in users:
        return []

    seed_index = users.index(seed_user)
    start = (seed_index // max_group_size) * max_group_size
    part = users[start:start + max_group_size]
    if len(part) <= 1:
        return []
    return part


def collect_user_options(
    user_id: int,
    user_checkins_valid: Dict[int, List[UserRecord]],
    coord_to_users: Dict[Tuple[float, float], Set[int]],
    coord_date_to_users: Dict[Tuple[Tuple[float, float], str], Set[int]],
    coord_to_ordered_users: Dict[Tuple[float, float], List[int]],
    coord_date_to_ordered_users: Dict[Tuple[Tuple[float, float], str], List[int]],
    user_coord_dates: Dict[int, Dict[Tuple[float, float], List[str]]],
    assigned_users: Set[int],
    max_group_size: int
) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    checkins = user_checkins_valid.get(user_id, [])
    coord_sequence = deduplicate_user_coord_sequence(checkins)

    diag = {
        "user_id": user_id,
        "coord_count": len(coord_sequence),
        "global_multi_coord_count": 0,
        "greedy_blocked_coord_count": 0,
        "date_split_failed_coord_count": 0,
        "attempted_coord_count": len(coord_sequence),
        "singleton_reason": "",
        "final_group_size": 0
    }

    options = []
    seen_signatures = set()

    for attempt_rank, coord in enumerate(coord_sequence):
        global_users = coord_to_users.get(coord, set())
        if len(global_users) > 1:
            diag["global_multi_coord_count"] += 1

        ordered_users = coord_to_ordered_users.get(coord, [])
        remaining_users = [u for u in ordered_users if u not in assigned_users]

        if len(global_users) > 1 and len(remaining_users) == 1:
            diag["greedy_blocked_coord_count"] += 1

        if len(remaining_users) <= 1:
            continue

        lat, lon = coord

        if len(remaining_users) <= max_group_size:
            signature = ("coordinate", coord, None, tuple(remaining_users))
            if signature not in seen_signatures:
                seen_signatures.add(signature)
                options.append({
                    "users": remaining_users,
                    "group_type": "coordinate",
                    "lat": lat,
                    "lon": lon,
                    "date_str": None,
                    "attempt_rank": attempt_rank,
                    "date_rank": -1
                })
            continue

        seed_dates = user_coord_dates.get(user_id, {}).get(coord, [])
        has_multi_date_option = False

        for date_rank, date_str in enumerate(seed_dates):
            ordered_sub_users = coord_date_to_ordered_users.get((coord, date_str), [])
            remaining_sub_users = [u for u in ordered_sub_users if u not in assigned_users]

            if len(remaining_sub_users) <= 1:
                continue

            has_multi_date_option = True

            if len(remaining_sub_users) <= max_group_size:
                signature = ("coordinate_date", coord, date_str, tuple(remaining_sub_users))
                if signature not in seen_signatures:
                    seen_signatures.add(signature)
                    options.append({
                        "users": remaining_sub_users,
                        "group_type": "coordinate_date",
                        "lat": lat,
                        "lon": lon,
                        "date_str": date_str,
                        "attempt_rank": attempt_rank,
                        "date_rank": date_rank
                    })
                continue

            part = get_seed_chunk(remaining_sub_users, user_id, max_group_size)
            if len(part) > 1:
                signature = ("coordinate_date", coord, date_str, tuple(part))
                if signature not in seen_signatures:
                    seen_signatures.add(signature)
                    options.append({
                        "users": part,
                        "group_type": "coordinate_date",
                        "lat": lat,
                        "lon": lon,
                        "date_str": date_str,
                        "attempt_rank": attempt_rank,
                        "date_rank": date_rank
                    })

        if seed_dates and not has_multi_date_option:
            diag["date_split_failed_coord_count"] += 1

    return options, diag


def select_best_option_for_user(
    user_id: int,
    options: List[Dict[str, Any]],
    initial_option_count: Dict[int, int]
) -> Optional[Dict[str, Any]]:
    if not options:
        return None

    best = None
    best_key = None

    for opt in options:
        other_users = [u for u in opt["users"] if u != user_id]
        rare_member_count = sum(1 for u in other_users if initial_option_count.get(u, 0) <= 1)
        scarcity_score = sum(1.0 / max(1, initial_option_count.get(u, 1)) for u in other_users)
        scarcity_scaled = int(round(scarcity_score * 1000000))

        key = (
            rare_member_count,
            scarcity_scaled,
            -len(opt["users"]),
            opt["attempt_rank"],
            opt["date_rank"],
            0 if opt["group_type"] == "coordinate" else 1
        )

        if best_key is None or key < best_key:
            best_key = key
            best = dict(opt)
            best["rare_member_count"] = rare_member_count
            best["scarcity_scaled"] = scarcity_scaled

    return best


def analyze_user_state(
    user_id: int,
    user_checkins_valid: Dict[int, List[UserRecord]],
    coord_to_users: Dict[Tuple[float, float], Set[int]],
    coord_date_to_users: Dict[Tuple[Tuple[float, float], str], Set[int]],
    coord_to_ordered_users: Dict[Tuple[float, float], List[int]],
    coord_date_to_ordered_users: Dict[Tuple[Tuple[float, float], str], List[int]],
    user_coord_dates: Dict[int, Dict[Tuple[float, float], List[str]]],
    assigned_users: Set[int],
    max_group_size: int,
    initial_option_count: Dict[int, int]
) -> Dict[str, Any]:
    options, diag = collect_user_options(
        user_id=user_id,
        user_checkins_valid=user_checkins_valid,
        coord_to_users=coord_to_users,
        coord_date_to_users=coord_date_to_users,
        coord_to_ordered_users=coord_to_ordered_users,
        coord_date_to_ordered_users=coord_date_to_ordered_users,
        user_coord_dates=user_coord_dates,
        assigned_users=assigned_users,
        max_group_size=max_group_size
    )

    best_option = select_best_option_for_user(user_id, options, initial_option_count)
    option_count = len(options)

    return {
        "option_count": option_count,
        "best_option": best_option,
        "diag": diag
    }


def build_user_priority_key(
    user_id: int,
    state: Dict[str, Any],
    user_rank: Dict[int, int]
) -> Tuple[int, int, int, int, int, int, int]:
    option_count = state["option_count"]
    best_option = state["best_option"]
    diag = state["diag"]

    if option_count > 0 and best_option is not None:
        return (
            0,
            option_count,
            best_option.get("rare_member_count", 0),
            best_option.get("scarcity_scaled", 0),
            -len(best_option["users"]),
            best_option.get("attempt_rank", 0),
            user_rank.get(user_id, 10 ** 12)
        )

    return (
        1,
        10 ** 9,
        -diag.get("greedy_blocked_coord_count", 0),
        -diag.get("global_multi_coord_count", 0),
        diag.get("coord_count", 0),
        10 ** 9,
        user_rank.get(user_id, 10 ** 12)
    )


def split_groups(
    user_checkins_valid: Dict[int, List[UserRecord]],
    user_order: List[int],
    coord_to_users: Dict[Tuple[float, float], Set[int]],
    coord_date_to_users: Dict[Tuple[Tuple[float, float], str], Set[int]],
    max_group_size: int
) -> Tuple[List[GroupInfo], List[Tuple[int, int]], Dict[int, Dict[str, Any]]]:
    """
    改进后的分组逻辑：
    1. 不再固定按用户首次出现顺序直接落组；
    2. 先为每个未分组用户收集“当前仍可形成多人组”的候选选项；
    3. 优先处理可选项最少的用户（most-constrained-first）；
    4. 在该用户的多个候选组之间，优先选择“占用稀缺用户更少”的组；
    5. 当用户当前已无任何可形成多人组的选项时，才回退为单用户组。
    """
    import heapq

    group_infos = []
    group_members = []
    assigned_users = set()
    next_group_id = 0
    user_group_diagnostics = {}

    user_coord_dates = build_coord_date_order_for_users(user_checkins_valid)
    coord_to_ordered_users, coord_date_to_ordered_users, user_rank = build_ordered_user_lists(
        user_order=user_order,
        coord_to_users=coord_to_users,
        coord_date_to_users=coord_date_to_users
    )

    empty_assigned_users = set()
    initial_option_count = {}
    for user_id in user_order:
        if not user_checkins_valid.get(user_id):
            continue
        initial_options, _diag = collect_user_options(
            user_id=user_id,
            user_checkins_valid=user_checkins_valid,
            coord_to_users=coord_to_users,
            coord_date_to_users=coord_date_to_users,
            coord_to_ordered_users=coord_to_ordered_users,
            coord_date_to_ordered_users=coord_date_to_ordered_users,
            user_coord_dates=user_coord_dates,
            assigned_users=empty_assigned_users,
            max_group_size=max_group_size
        )
        initial_option_count[user_id] = len(initial_options)

    heap = []
    for user_id in user_order:
        if not user_checkins_valid.get(user_id):
            continue
        state = analyze_user_state(
            user_id=user_id,
            user_checkins_valid=user_checkins_valid,
            coord_to_users=coord_to_users,
            coord_date_to_users=coord_date_to_users,
            coord_to_ordered_users=coord_to_ordered_users,
            coord_date_to_ordered_users=coord_date_to_ordered_users,
            user_coord_dates=user_coord_dates,
            assigned_users=assigned_users,
            max_group_size=max_group_size,
            initial_option_count=initial_option_count
        )
        key = build_user_priority_key(user_id, state, user_rank)
        heapq.heappush(heap, (key, user_id))

    while heap:
        popped_key, user_id = heapq.heappop(heap)
        if user_id in assigned_users:
            continue

        current_state = analyze_user_state(
            user_id=user_id,
            user_checkins_valid=user_checkins_valid,
            coord_to_users=coord_to_users,
            coord_date_to_users=coord_date_to_users,
            coord_to_ordered_users=coord_to_ordered_users,
            coord_date_to_ordered_users=coord_date_to_ordered_users,
            user_coord_dates=user_coord_dates,
            assigned_users=assigned_users,
            max_group_size=max_group_size,
            initial_option_count=initial_option_count
        )
        current_key = build_user_priority_key(user_id, current_state, user_rank)

        if current_key != popped_key:
            heapq.heappush(heap, (current_key, user_id))
            continue

        diag = current_state["diag"]
        best_option = current_state["best_option"]

        if current_state["option_count"] > 0 and best_option is not None:
            next_group_id = create_group(
                group_infos=group_infos,
                group_members=group_members,
                assigned_users=assigned_users,
                next_group_id=next_group_id,
                users=best_option["users"],
                group_type=best_option["group_type"],
                lat=best_option["lat"],
                lon=best_option["lon"],
                date_str=best_option["date_str"]
            )
            diag["singleton_reason"] = "non_singleton_group_created"
            diag["final_group_size"] = len(best_option["users"])
            user_group_diagnostics[user_id] = diag
            continue

        checkins = user_checkins_valid.get(user_id, [])
        if not checkins:
            continue

        fallback = checkins[0]
        next_group_id = create_group(
            group_infos=group_infos,
            group_members=group_members,
            assigned_users=assigned_users,
            next_group_id=next_group_id,
            users=[user_id],
            group_type="coordinate",
            lat=fallback.lat,
            lon=fallback.lon,
            date_str=None
        )
        diag["singleton_reason"] = "singleton_created"
        diag["final_group_size"] = 1
        user_group_diagnostics[user_id] = diag

    return group_infos, group_members, user_group_diagnostics


def coord_to_grid_cell(lat: float, lon: float) -> Tuple[int, int]:
    """
    0.5 * 0.5 网格划分：
    - 经度方向区间按 ((grid_x-1)*0.5, grid_x*0.5]
    - 纬度方向区间按 ((grid_y-1)*0.5, grid_y*0.5]
    - 因此 grid_x = ceil(lon / 0.5) = ceil(2 * lon)
      grid_y = ceil(lat / 0.5) = ceil(2 * lat)

    返回的 grid_x / grid_y 仍为整数索引，只是现在每增加 1，
    表示移动 0.5 个坐标单位，而不是 1 个坐标单位。
    """
    grid_x = int(math.ceil(lon * 2.0))
    grid_y = int(math.ceil(lat * 2.0))
    return grid_x, grid_y


def build_user_average_records(
    user_checkins_valid: Dict[int, List[UserRecord]]
) -> Dict[int, UserRecord]:
    """
    Grid 用：对每个用户统计其所有有效 check-in 坐标并取平均坐标。
    time/date/location_id 对 grid 不重要，这里沿用第一条有效记录的时间与 location_id。
    """
    user_records = {}

    for user_id, records in user_checkins_valid.items():
        if not records:
            continue

        avg_lat = sum(r.lat for r in records) / float(len(records))
        avg_lon = sum(r.lon for r in records) / float(len(records))
        first = records[0]

        user_records[user_id] = UserRecord(
            user_id=user_id,
            time_str=first.time_str,
            date_str=first.date_str,
            lat=avg_lat,
            lon=avg_lon,
            location_id=first.location_id
        )

    return user_records


def build_grids(
    user_records: Dict[int, UserRecord]
) -> Tuple[List[GridInfo], List[Tuple[int, int]], Dict[int, int]]:
    grid_users = defaultdict(list)

    for user_id, rec in user_records.items():
        gx, gy = coord_to_grid_cell(rec.lat, rec.lon)
        grid_users[(gx, gy)].append(user_id)

    grid_infos = []
    grid_members = []
    user_to_grid = {}
    next_grid_id = 0

    for (gx, gy), users in grid_users.items():
        gid = next_grid_id
        next_grid_id += 1

        grid_infos.append(GridInfo(
            grid_id=gid,
            grid_x=gx,
            grid_y=gy,
            size=len(users)
        ))

        for uid in users:
            grid_members.append((gid, uid))
            user_to_grid[uid] = gid

    return grid_infos, grid_members, user_to_grid


def write_graph_edges(output_file: Path, directed_edges: List[Tuple[int, int, float]]) -> None:
    with open(output_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["src", "dst", "prob"])
        for src, dst, prob in directed_edges:
            writer.writerow([src, dst, "{:.12f}".format(prob)])


def write_group_files(
    meta_file: Path,
    members_file: Path,
    group_infos: List[GroupInfo],
    group_members: List[Tuple[int, int]]
) -> None:
    with open(meta_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["group_id", "size", "group_type", "lat", "lon", "date"])
        for g in group_infos:
            writer.writerow([g.group_id, g.size, g.group_type, g.lat, g.lon, g.date_str or ""])

    with open(members_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["group_id", "user_id"])
        for group_id, user_id in group_members:
            writer.writerow([group_id, user_id])


def write_grid_files(
    meta_file: Path,
    members_file: Path,
    grid_infos: List[GridInfo],
    grid_members: List[Tuple[int, int]]
) -> None:
    with open(meta_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["grid_id", "grid_x", "grid_y", "size"])
        for g in grid_infos:
            writer.writerow([g.grid_id, g.grid_x, g.grid_y, g.size])

    with open(members_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["grid_id", "user_id"])
        for grid_id, user_id in grid_members:
            writer.writerow([grid_id, user_id])


def count_forced_single_user_groups(
    group_members: List[Tuple[int, int]],
    user_to_coords: Dict[int, Set[Tuple[float, float]]],
    coord_to_users: Dict[Tuple[float, float], Set[int]]
) -> int:
    """
    统计有多少 single user group 属于“必然单用户组”：
    - 该用户只对应一组经纬度
    - 且这组经纬度也只对应该用户
    """
    group_to_users = defaultdict(list)
    for group_id, user_id in group_members:
        group_to_users[group_id].append(user_id)

    forced_single_user_count = 0

    for _group_id, users in group_to_users.items():
        if len(users) != 1:
            continue

        user_id = users[0]
        coords = user_to_coords.get(user_id, set())

        if len(coords) != 1:
            continue

        only_coord = next(iter(coords))
        coord_users = coord_to_users.get(only_coord, set())

        if len(coord_users) == 1 and user_id in coord_users:
            forced_single_user_count += 1

    return forced_single_user_count


def classify_singleton_reason(
    user_id: int,
    user_to_coords: Dict[int, Set[Tuple[float, float]]],
    coord_to_users: Dict[Tuple[float, float], Set[int]],
    user_group_diagnostics: Dict[int, Dict[str, Any]]
) -> str:
    coords = user_to_coords.get(user_id, set())
    diag = user_group_diagnostics.get(user_id, {})

    if len(coords) == 1:
        only_coord = next(iter(coords))
        if len(coord_to_users.get(only_coord, set())) == 1:
            return "simple_forced_singleton"

    if coords and all(len(coord_to_users.get(coord, set())) == 1 for coord in coords):
        return "multi_coord_but_always_alone_singleton"

    if diag.get("date_split_failed_coord_count", 0) > 0:
        return "date_split_singleton"

    if diag.get("greedy_blocked_coord_count", 0) > 0:
        return "greedy_blocked_singleton"

    return "other_singleton"



def build_singleton_diagnostics(
    group_members: List[Tuple[int, int]],
    user_to_coords: Dict[int, Set[Tuple[float, float]]],
    coord_to_users: Dict[Tuple[float, float], Set[int]],
    user_group_diagnostics: Dict[int, Dict[str, Any]]
) -> Dict[str, Any]:
    group_to_users = defaultdict(list)
    for group_id, user_id in group_members:
        group_to_users[group_id].append(user_id)

    counts = {
        "single_user_group_count": 0,
        "simple_forced_singleton_count": 0,
        "multi_coord_but_always_alone_singleton_count": 0,
        "date_split_singleton_count": 0,
        "greedy_blocked_singleton_count": 0,
        "other_singleton_count": 0
    }

    user_reason_rows = []

    for _group_id, users in group_to_users.items():
        if len(users) != 1:
            continue

        user_id = users[0]
        reason = classify_singleton_reason(
            user_id=user_id,
            user_to_coords=user_to_coords,
            coord_to_users=coord_to_users,
            user_group_diagnostics=user_group_diagnostics
        )
        counts["single_user_group_count"] += 1
        counts[reason + "_count"] += 1

        diag = user_group_diagnostics.get(user_id, {})
        user_reason_rows.append({
            "user_id": user_id,
            "singleton_reason": reason,
            "coord_count": len(user_to_coords.get(user_id, set())),
            "global_multi_coord_count": diag.get("global_multi_coord_count", 0),
            "greedy_blocked_coord_count": diag.get("greedy_blocked_coord_count", 0),
            "date_split_failed_coord_count": diag.get("date_split_failed_coord_count", 0),
            "attempted_coord_count": diag.get("attempted_coord_count", 0)
        })

    counts["singleton_reason_sum_check"] = (
        counts["simple_forced_singleton_count"]
        + counts["multi_coord_but_always_alone_singleton_count"]
        + counts["date_split_singleton_count"]
        + counts["greedy_blocked_singleton_count"]
        + counts["other_singleton_count"]
    )
    counts["singleton_reason_sum_matches_total"] = (
        counts["singleton_reason_sum_check"] == counts["single_user_group_count"]
    )

    return {
        "counts": counts,
        "user_rows": user_reason_rows
    }




def split_user_average_records_by_coord_range(
    user_records: Dict[int, UserRecord],
    lat_min: float = -90.0,
    lat_max: float = 90.0,
    lon_min: float = -180.0,
    lon_max: float = 180.0
) -> Tuple[Dict[int, UserRecord], Dict[int, UserRecord]]:
    """
    按“最终计算出的平均坐标是否落在合法经纬度范围内”拆分用户。
    合法范围：
    - 纬度 avg_lat ∈ [lat_min, lat_max]
    - 经度 avg_lon ∈ [lon_min, lon_max]

    只要 avg_lat 或 avg_lon 有一个越界，该用户就：
    - 从 grid 中剔除
    - 不参与 group 分配
    - 不出现在 2D 散点图中
    - 但仍然保留在 graph 中
    """
    valid_records = {}
    invalid_records = {}

    for user_id, rec in user_records.items():
        if lat_min <= rec.lat <= lat_max and lon_min <= rec.lon <= lon_max:
            valid_records[user_id] = rec
        else:
            invalid_records[user_id] = rec

    return valid_records, invalid_records


def filter_grouping_inputs_by_allowed_users(
    allowed_users: Set[int],
    user_checkins_valid: Dict[int, List[UserRecord]],
    user_order: List[int],
    coord_to_users: Dict[Tuple[float, float], Set[int]],
    coord_date_to_users: Dict[Tuple[Tuple[float, float], str], Set[int]],
    user_to_coords: Dict[int, Set[Tuple[float, float]]]
) -> Tuple[
    Dict[int, List[UserRecord]],
    List[int],
    Dict[Tuple[float, float], Set[int]],
    Dict[Tuple[Tuple[float, float], str], Set[int]],
    Dict[int, Set[Tuple[float, float]]]
]:
    filtered_user_checkins = {
        user_id: records
        for user_id, records in user_checkins_valid.items()
        if user_id in allowed_users
    }

    filtered_user_order = [u for u in user_order if u in allowed_users]

    filtered_coord_to_users = {}
    for coord, users in coord_to_users.items():
        kept = {u for u in users if u in allowed_users}
        if kept:
            filtered_coord_to_users[coord] = kept

    filtered_coord_date_to_users = {}
    for key, users in coord_date_to_users.items():
        kept = {u for u in users if u in allowed_users}
        if kept:
            filtered_coord_date_to_users[key] = kept

    filtered_user_to_coords = {
        user_id: coords
        for user_id, coords in user_to_coords.items()
        if user_id in allowed_users
    }

    return (
        filtered_user_checkins,
        filtered_user_order,
        filtered_coord_to_users,
        filtered_coord_date_to_users,
        filtered_user_to_coords
    )


def remove_singleton_groups_and_reindex(
    group_infos: List[GroupInfo],
    group_members: List[Tuple[int, int]]
) -> Tuple[List[GroupInfo], List[Tuple[int, int]], Set[int]]:
    """
    将所有单用户组撤销：
    - 这些用户保留在 graph / grid 中
    - 但不再拥有任何 group
    - 剩余 group_id 重新连续编号
    """
    old_gid_to_users = defaultdict(list)
    for gid, uid in group_members:
        old_gid_to_users[gid].append(uid)

    kept_old_gids = []
    removed_singleton_users = set()
    for g in group_infos:
        users = old_gid_to_users.get(g.group_id, [])
        if len(users) <= 1:
            removed_singleton_users.update(users)
            continue
        kept_old_gids.append(g.group_id)

    gid_remap = {old_gid: new_gid for new_gid, old_gid in enumerate(kept_old_gids)}

    new_group_infos = []
    for g in group_infos:
        if g.group_id not in gid_remap:
            continue
        new_group_infos.append(GroupInfo(
            group_id=gid_remap[g.group_id],
            size=g.size,
            group_type=g.group_type,
            lat=g.lat,
            lon=g.lon,
            date_str=g.date_str
        ))

    new_group_members = []
    for gid, uid in group_members:
        if gid not in gid_remap:
            continue
        new_group_members.append((gid_remap[gid], uid))

    return new_group_infos, new_group_members, removed_singleton_users

def summarize_group_sizes(
    sizes: List[int],
    forced_single_user_group_count: int
) -> Dict[str, float]:
    if not sizes:
        return {
            "count": 0,
            "avg": 0,
            "max": 0,
            "min": 0,
            "median": 0,
            "single_user_group_count": 0,
            "forced_single_user_group_count": 0
        }

    return {
        "count": len(sizes),
        "avg": sum(sizes) / float(len(sizes)),
        "max": max(sizes),
        "min": min(sizes),
        "median": statistics.median(sizes),
        "single_user_group_count": sum(1 for x in sizes if x == 1),
        "forced_single_user_group_count": forced_single_user_group_count
    }


def summarize_sizes(sizes: List[int]) -> Dict[str, float]:
    if not sizes:
        return {
            "count": 0,
            "avg": 0,
            "max": 0,
            "min": 0,
            "median": 0
        }

    return {
        "count": len(sizes),
        "avg": sum(sizes) / float(len(sizes)),
        "max": max(sizes),
        "min": min(sizes),
        "median": statistics.median(sizes)
    }


def build_location_stats(
    valid_user_records: Dict[int, UserRecord],
    invalid_user_records: Dict[int, UserRecord],
    all_users_seen: Set[int],
    users_with_any_valid_coordinate: Set[int]
) -> Dict[str, object]:
    if valid_user_records:
        lats = [rec.lat for rec in valid_user_records.values()]
        lons = [rec.lon for rec in valid_user_records.values()]
        coordinate_bounds = {
            "min_lat": min(lats),
            "max_lat": max(lats),
            "min_lon": min(lons),
            "max_lon": max(lons)
        }
    else:
        coordinate_bounds = {
            "min_lat": None,
            "max_lat": None,
            "min_lon": None,
            "max_lon": None
        }

    return {
        "coordinate_bounds": coordinate_bounds,
        "total_users_seen_in_checkins": len(all_users_seen),
        "users_with_any_valid_coordinate": len(users_with_any_valid_coordinate),
        "users_with_only_invalid_zero_coordinates": len(all_users_seen - users_with_any_valid_coordinate),
        "users_with_average_coordinate_kept_for_grid_group_plot": len(valid_user_records),
        "users_removed_from_grid_group_plot_due_to_avg_coord_out_of_range": len(invalid_user_records)
    }


def write_user_average_coords(output_file: Path, user_records: Dict[int, UserRecord]) -> None:
    with open(output_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["user_id", "avg_lat", "avg_lon"])
        for user_id in sorted(user_records.keys()):
            rec = user_records[user_id]
            writer.writerow([user_id, rec.lat, rec.lon])


def plot_user_average_coords(output_file: Path, user_records: Dict[int, UserRecord]) -> None:
    lons = []
    lats = []
    for rec in user_records.values():
        lons.append(rec.lon)
        lats.append(rec.lat)

    fig, ax = plt.subplots(figsize=(10, 8))
    if lons and lats:
        ax.scatter(lons, lats, s=4, alpha=0.5)

    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.set_title("Users on 2D plane (average coordinates)")
    ax.grid(True, linewidth=0.3, alpha=0.4)
    fig.tight_layout()
    fig.savefig(output_file, dpi=300)
    plt.close(fig)


def build_summary(
    nodes: Set[int],
    input_edges: List[Tuple[int, int]],
    directed_edges: List[Tuple[int, int, float]],
    degree: Dict[int, int],
    group_infos: List[GroupInfo],
    group_members: List[Tuple[int, int]],
    grid_infos: List[GridInfo],
    max_group_size: int,
    location_stats: Dict[str, object],
    forced_single_user_group_count: int,
    removed_singleton_group_count: int,
    removed_singleton_user_count: int
) -> Dict[str, object]:
    group_sizes = [g.size for g in group_infos]
    grid_sizes = [g.size for g in grid_infos]
    degree_values = list(degree.values())

    summary = {
        "config": {
            "max_group_size": max_group_size,
            "grid_cell_size": 0.5,
            "avg_coord_keep_range": {"lat": [-90.0, 90.0], "lon": [-180.0, 180.0]}
        },
        "graph_stats": {
            "node_count": len(nodes),
            "input_edge_count": len(input_edges),
            "directed_edge_count": len(directed_edges),
            "avg_degree": (sum(degree_values) / float(len(degree_values))) if degree_values else 0,
            "max_degree": max(degree_values) if degree_values else 0,
            "min_degree": min(degree_values) if degree_values else 0
        },
        "group_stats": summarize_group_sizes(group_sizes, forced_single_user_group_count),
        "grid_stats": summarize_sizes(grid_sizes),
        "location_stats": location_stats,
        "cleanup_stats": {
            "removed_singleton_group_count": removed_singleton_group_count,
            "removed_singleton_user_count": removed_singleton_user_count
        }
    }
    return summary


def write_singleton_diagnostics_csv(output_file: Path, rows: List[Dict[str, Any]]) -> None:
    with open(output_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "user_id",
            "singleton_reason",
            "coord_count",
            "global_multi_coord_count",
            "greedy_blocked_coord_count",
            "date_split_failed_coord_count",
            "attempted_coord_count"
        ])
        for row in rows:
            writer.writerow([
                row["user_id"],
                row["singleton_reason"],
                row["coord_count"],
                row["global_multi_coord_count"],
                row["greedy_blocked_coord_count"],
                row["date_split_failed_coord_count"],
                row["attempted_coord_count"]
            ])


def write_summary(summary_file: Path, summary: Dict[str, object]) -> None:
    with open(summary_file, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)


def print_summary(summary: Dict[str, object]) -> None:
    print("=== Preprocess Summary ===")

    print("[Graph]")
    for k, v in summary["graph_stats"].items():
        print("  {}: {}".format(k, v))

    print("[Groups]")
    for k, v in summary["group_stats"].items():
        print("  {}: {}".format(k, v))

    print("[Grids]")
    for k, v in summary["grid_stats"].items():
        print("  {}: {}".format(k, v))

    print("[Location]")
    for k, v in summary["location_stats"].items():
        print("  {}: {}".format(k, v))


def main() -> None:
    edge_file = r"D:\STUDY\PHD\LAB\PAPER\Graph\Influence Maximization\PROJECT\Dataset\Gowalla_edges.txt"
    checkin_file = r"D:\STUDY\PHD\LAB\PAPER\Graph\Influence Maximization\PROJECT\Dataset\Gowalla_totalCheckins.txt"
    output_dir = Path("preprocess_output")
    output_dir.mkdir(parents=True, exist_ok=True)

    input_edges, degree, nodes = read_graph_edges(edge_file)
    directed_edges = build_directed_prob_edges(input_edges, degree)

    (
        user_checkins_valid,
        user_order,
        all_users_seen,
        users_with_any_valid_coordinate,
        coord_to_users,
        coord_date_to_users,
        user_to_coords
    ) = read_checkin_data(checkin_file)
    avg_user_records_all = build_user_average_records(user_checkins_valid)
    avg_user_records_valid, avg_user_records_invalid = split_user_average_records_by_coord_range(
        avg_user_records_all,
        lat_min=-90.0,
        lat_max=90.0,
        lon_min=-180.0,
        lon_max=180.0
    )

    allowed_group_users = set(avg_user_records_valid.keys())
    (
        user_checkins_for_group,
        user_order_for_group,
        coord_to_users_for_group,
        coord_date_to_users_for_group,
        user_to_coords_for_group
    ) = filter_grouping_inputs_by_allowed_users(
        allowed_users=allowed_group_users,
        user_checkins_valid=user_checkins_valid,
        user_order=user_order,
        coord_to_users=coord_to_users,
        coord_date_to_users=coord_date_to_users,
        user_to_coords=user_to_coords
    )

    group_infos, group_members, user_group_diagnostics = split_groups(
        user_checkins_valid=user_checkins_for_group,
        user_order=user_order_for_group,
        coord_to_users=coord_to_users_for_group,
        coord_date_to_users=coord_date_to_users_for_group,
        max_group_size=MAX_GROUP_SIZE
    )

    removed_singleton_group_count = sum(1 for g in group_infos if g.size == 1)
    group_infos, group_members, removed_singleton_users = remove_singleton_groups_and_reindex(
        group_infos,
        group_members
    )

    grid_infos, grid_members, user_to_grid = build_grids(avg_user_records_valid)

    forced_single_user_group_count = count_forced_single_user_groups(
        group_members=group_members,
        user_to_coords=user_to_coords_for_group,
        coord_to_users=coord_to_users_for_group
    )

    location_stats = build_location_stats(
        valid_user_records=avg_user_records_valid,
        invalid_user_records=avg_user_records_invalid,
        all_users_seen=all_users_seen,
        users_with_any_valid_coordinate=users_with_any_valid_coordinate
    )

    write_graph_edges(output_dir / "graph_edges.csv", directed_edges)
    write_group_files(
        output_dir / "group_meta.csv",
        output_dir / "group_members.csv",
        group_infos,
        group_members
    )
    write_grid_files(
        output_dir / "grid_meta.csv",
        output_dir / "grid_members.csv",
        grid_infos,
        grid_members
    )
    write_user_average_coords(output_dir / "user_average_coords.csv", avg_user_records_valid)
    plot_user_average_coords(output_dir / "user_average_coords_2d.png", avg_user_records_valid)

    summary = build_summary(
        nodes=nodes,
        input_edges=input_edges,
        directed_edges=directed_edges,
        degree=degree,
        group_infos=group_infos,
        group_members=group_members,
        grid_infos=grid_infos,
        max_group_size=MAX_GROUP_SIZE,
        location_stats=location_stats,
        forced_single_user_group_count=forced_single_user_group_count,
        removed_singleton_group_count=removed_singleton_group_count,
        removed_singleton_user_count=len(removed_singleton_users)
    )
    write_summary(output_dir / "preprocess_summary.json", summary)
    print_summary(summary)


if __name__ == "__main__":
    main()
