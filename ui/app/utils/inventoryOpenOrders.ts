import type { InventoryOrderListItem } from '~/types/inventory'

// An order is "open" until the product has arrived.
// 'tentative' is the order list (not ordered yet), 'ordered' is placed with the supplier.
const OPEN_ORDER_STATUSES = ['ordered', 'tentative']

/**
 * Finds the open orders of one material, newest first.
 * Used to warn the user before a second order for the same material is created.
 *
 * Accepted data example:
 * - `orders = [{ id: 15, material: { id: 3 }, status: 'tentative', order_date: '2026-12-01T00:00:00Z', ... }, { id: 9, material: { id: 3 }, status: 'product_arrived', ... }]`
 * - `materialId = 3`
 *
 * Returned data example:
 * - `[{ id: 15, material: { id: 3 }, status: 'tentative', order_date: '2026-12-01T00:00:00Z', ... }]`
 */
export const findOpenOrdersForMaterial = (
  orders: InventoryOrderListItem[],
  materialId: number,
): InventoryOrderListItem[] => {
  const openOrders = orders.filter((order) => {
    return order.material.id === materialId && OPEN_ORDER_STATUSES.includes(order.status)
  })

  openOrders.sort((leftOrder, rightOrder) => {
    const leftDate = new Date(leftOrder.order_date).getTime()
    const rightDate = new Date(rightOrder.order_date).getTime()
    return rightDate - leftDate
  })

  return openOrders
}
